module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A, K_B

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)
const CS_STEP = 1.0e-20

# Gross's supplied Fortran coefficients, retaining the extra printed precision.
# Rows correspond to polynomial powers 0:6; columns to chain-length terms 0:2.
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
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218, -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114, 3.0 * 1.29752244631769, -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162, -4.0 * 4.30386791194303, 4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499, -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698, -6.0 * 26.9710769414608, 6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685, -7.0 * 23.6010990650801, -7.0 * 4.23812936930675)
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(v, n, name; positive=false)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    length(v) == n || throw(ArgumentError("$name must have $n entries"))
    all(z -> z isa Real, v) || throw(ArgumentError("$name must be real"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name must be finite"))
    if positive
        all(z -> z > 0.0, w) ||
            throw(ArgumentError("$name entries must be positive"))
    end
    return w
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    composition = _vector(x, n, "x")
    all(z -> z >= 0.0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total
    segments = _vector(m, n, "m"; positive=true)
    diameters = _vector(sigma, n, "sigma_A"; positive=true)
    energies = _vector(epsilon, n, "epsilon_K"; positive=true)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be $n by $n"))
    all(z -> z isa Real, kij) || throw(ArgumentError("kij must be real"))
    interactions = Float64.(Matrix(kij))
    all(isfinite, interactions) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(interactions[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        interactions[i, i] = 0.0
        for j in 1:(i - 1)
            abs(interactions[i, j] - interactions[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (interactions[i, j] + interactions[j, i]) / 2.0
            interactions[i, j] = k
            interactions[j, i] = k
        end
    end
    return temperature, composition,
           Parameters(segments, diameters, energies, interactions)
end

# Internal formulas deliberately accept complex T or unconstrained complex x.
# Complex-step differentiation therefore acts on the actual Helmholtz formula,
# including diameters, mixing rules, chain coefficients and contact values.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    mbar = sum(x[i] * p.m[i] for i in 1:n)
    q = [(pi / 6.0) * sum(x[i] * p.m[i] * d[i]^k for i in 1:n)
         for k in 0:3]
    f = (mbar - 1.0) / mbar
    g = f * (mbar - 2.0) / mbar
    a = ntuple(i -> AP[i][1] + f * AP[i][2] + g * AP[i][3], 7)
    b = ntuple(i -> BP[i][1] + f * BP[i][2] + g * BP[i][3], 7)
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j])
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * (eij / T)
        s2 += weight * (eij / T)^2
    end
    return (d=d, mbar=mbar, q=q, a=a, b=b, s1=s1, s2=s2, x=x, m=p.m)
end

function _poly(c, eta)
    value = c[7]
    for j in 6:-1:1
        value = value * eta + c[j]
    end
    return value
end

# Derivative of eta * I(eta), not just I(eta).
function _weighted_poly(c, eta)
    value = 7.0 * c[7]
    for j in 6:-1:1
        value = value * eta + j * c[j]
    end
    return value
end

function _compressibility_terms(mbar, eta)
    u = 1.0 - eta
    a = (8.0 * eta - 2.0 * eta^2) / u^4
    b = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    # The reciprocal corrects the documented misprint in paper equation A.11.
    c1 = inv(1.0 + mbar * a + (1.0 - mbar) * b)
    da = (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5
    db = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (u * (2.0 - eta))^3
    c2 = -c1^2 * (mbar * da + (1.0 - mbar) * db)
    return c1, c2
end

# Reduced residual Helmholtz energy Ares/(N*k*T).
# rho is molecular number density in angstrom^-3.
function _alpha(pr, rho)
    q0, q1, q2, q3 = pr.q
    eta = rho * q3
    u = 1.0 - eta
    b = q1 * q2 / (q0 * q3)
    c = q2^3 / (q0 * q3^2)
    # Algebraic cancellation of density factors makes the zero-density limit
    # regular, while log1p preserves the dilute limit.
    ahs = 3.0 * eta * b / u + eta * c / u^2 +
          (c - 1.0) * log1p(-eta)
    ahc = pr.mbar * ahs
    z2 = rho * q2
    for i in eachindex(pr.x)
        r = pr.d[i] / 2.0
        gm = eta / u + 3.0 * r * z2 / u^2 + 2.0 * (r * z2)^2 / u^3
        ahc += pr.x[i] * (1.0 - pr.m[i]) * log1p(gm)
    end
    c1, _ = _compressibility_terms(pr.mbar, eta)
    adisp = -2.0 * pi * rho * _poly(pr.a, eta) * pr.s1 -
            pi * rho * pr.mbar * c1 * _poly(pr.b, eta) * pr.s2
    return ahc + adisp
end

function _z(pr, eta)
    q0, q1, q2, q3 = pr.q
    rho = eta / q3
    z2 = rho * q2
    u = 1.0 - eta
    b = q1 * q2 / (q0 * q3)
    c = q2^3 / (q0 * q3^2)
    zhc = pr.mbar * (eta / u + 3.0 * eta * b / u^2 +
                     eta^2 * c * (3.0 - eta) / u^3)
    for i in eachindex(pr.x)
        r = pr.d[i] / 2.0
        gm = eta / u + 3.0 * r * z2 / u^2 + 2.0 * (r * z2)^2 / u^3
        rho_dg = eta / u^2 +
                 r * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
                 r^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        zhc += pr.x[i] * (1.0 - pr.m[i]) * rho_dg / (1.0 + gm)
    end
    c1, c2 = _compressibility_terms(pr.mbar, eta)
    zd = -2.0 * pi * rho * _weighted_poly(pr.a, eta) * pr.s1 -
         pi * rho * pr.mbar * pr.s2 *
         (c1 * _weighted_poly(pr.b, eta) + c2 * eta * _poly(pr.b, eta))
    return 1.0 + zhc + zd
end

function _alpha_T(T, rho, x, p)
    h = CS_STEP * max(1.0, T)
    return imag(_alpha(_prepare(complex(T, h), x, p), rho)) / h
end

function _alpha_x(T, rho, x, p)
    result = zeros(length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, CS_STEP)
        result[i] = imag(_alpha(_prepare(T, xc, p), rho)) / CS_STEP
    end
    return result
end

function _pressure_slope(pr, scale, eta)
    z = _z(pr, complex(eta, CS_STEP))
    zr = real(z)
    return scale * eta * zr, scale * (zr + eta * imag(z) / CS_STEP)
end

const ETA_GRID = vcat(
    0.0,
    10.0 .^ collect(range(-14.0, -2.0; length=96)),
    collect(range(0.01, ETA_MAX; length=641))[2:end]
)

function _turning_point(pr, scale, left, right, fl)
    for iteration in 1:80
        mid = (left + right) / 2.0
        _, fm = _pressure_slope(pr, scale, mid)
        isfinite(fm) || error("nonfinite pressure derivative during root isolation")
        if fm == 0.0 || right - left <= 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(fl)
            left, fl = mid, fm
        else
            right = mid
        end
    end
    return (left + right) / 2.0
end

# Isolate monotonic density intervals before solving a pressure equation.
function _isotherm(T, x, p)
    pr = _prepare(T, x, p)
    scale = R * T / (NUMBER_DENSITY_FACTOR * pr.q[4])
    isfinite(scale) && scale > 0.0 ||
        error("parameters produce an unrepresentable density or pressure scale")
    turns = Float64[]
    previous_eta = ETA_GRID[1]
    _, previous_d = _pressure_slope(pr, scale, previous_eta)
    for eta in ETA_GRID[2:end]
        _, derivative = _pressure_slope(pr, scale, eta)
        isfinite(derivative) ||
            error("nonfinite EOS derivative on the physical packing interval")
        if derivative == 0.0
            push!(turns, eta)
        elseif previous_d != 0.0 && signbit(derivative) != signbit(previous_d)
            root = _turning_point(pr, scale, previous_eta, eta, previous_d)
            if isempty(turns) || abs(root - turns[end]) > 1.0e-12
                push!(turns, root)
            end
        end
        previous_eta, previous_d = eta, derivative
    end
    bounds = vcat(0.0, turns, ETA_MAX)
    pressures = [scale * eta * _z(pr, eta) for eta in bounds]
    return (T=T, pr=pr, scale=scale, turns=turns, bounds=bounds,
            pressures=pressures)
end

function _solve_eta(iso, P, left, right)
    eta = clamp(P / iso.scale, left, right)
    if !(left < eta < right)
        eta = (left + right) / 2.0
    end
    best_eta = eta
    best_error = Inf
    tight = max(1.0e-7, 2.0e-11 * P)
    relaxed = max(2.0e-5, 1.0e-8 * P)
    for iteration in 1:120
        pressure, derivative = _pressure_slope(iso.pr, iso.scale, eta)
        f = pressure - P
        if !isfinite(f) || !isfinite(derivative)
            return nothing
        end
        if abs(f) < best_error
            best_eta, best_error = eta, abs(f)
        end
        if abs(f) <= tight
            return eta
        end
        if f > 0.0
            right = eta
        else
            left = eta
        end
        if right - left <= 8.0 * eps(max(abs(eta), 1.0e-100))
            return best_error <= relaxed ? best_eta : nothing
        end
        next_eta = derivative > 0.0 ? eta - f / derivative : NaN
        if !isfinite(next_eta) || !(left < next_eta < right)
            next_eta = (left + right) / 2.0
        end
        eta = next_eta
    end
    return best_error <= relaxed ? best_eta : nothing
end

function _roots(iso, P)
    result = Float64[]
    for j in 1:(length(iso.bounds) - 1)
        left, right = iso.bounds[j], iso.bounds[j + 1]
        pl, pr = iso.pressures[j], iso.pressures[j + 1]
        _, dm = _pressure_slope(iso.pr, iso.scale, (left + right) / 2.0)
        if dm <= 0.0 || !(pl <= P <= pr)
            continue
        end
        eta = _solve_eta(iso, P, left, right)
        eta === nothing && continue
        eta > 0.0 || continue
        _, derivative = _pressure_slope(iso.pr, iso.scale, eta)
        derivative > 0.0 || continue
        if isempty(result) || abs(eta - result[end]) > 1.0e-12
            push!(result, eta)
        end
    end
    return result
end

function _gibbs_reduced(iso, P, eta)
    rho = eta / iso.pr.q[4]
    z = P / (iso.scale * eta)
    return _alpha(iso.pr, rho) + z - 1.0 - log(z)
end

function _select_root(iso, P, phase)
    roots = _roots(iso, P)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    values = [_gibbs_reduced(iso, P, eta) for eta in roots]
    return roots[argmin(values)]
end

function _lnphi(iso, P, eta, p)
    rho = eta / iso.pr.q[4]
    z = P / (iso.scale * eta)
    a = _alpha(iso.pr, rho)
    ax = _alpha_x(iso.T, rho, iso.pr.x, p)
    correction = sum(iso.pr.x[i] * ax[i] for i in eachindex(ax))
    lnphi = [a + z - 1.0 - log(z) + ax[i] - correction for i in eachindex(ax)]
    return (lnphi=lnphi, a=a, Z=z, rho=rho)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_TP_J_mol_K=NaN,
            Gres_J_mol=NaN, lnphi=fill(NaN, n), eta=NaN, P_Pa=NaN,
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified molar density. Zero density is
supported as an exact ideal-gas limit. Negative pressures and mechanically
unstable densities can be evaluated; `converged` denotes finite evaluation,
not phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, x0, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho_mol = Float64(rho_mol_m3)
    isfinite(rho_mol) && rho_mol >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    pr = _prepare(T, x0, p)
    rho = rho_mol * NUMBER_DENSITY_FACTOR
    eta = rho * pr.q[4]
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below closest packing"))
    z = _z(pr, eta)
    a = _alpha(pr, rho)
    pressure = rho_mol * R * T * z
    ok = all(isfinite, (pressure, z, a))
    _, dp = _pressure_slope(pr, R * T / (NUMBER_DENSITY_FACTOR * pr.q[4]), eta)
    return (P_Pa=pressure, Z=z, Ares_J_mol=R * T * a, eta=eta,
            mechanically_stable=(dp > 0.0), converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the pressure equation on the requested mechanically stable density
branch. `phase` is "vapor", "liquid", or "stable"; the last chooses minimum
homogeneous Gibbs energy at the supplied composition. Caloric outputs are
molar residual properties. `Sres_J_mol_K` uses an ideal gas at the same T
and density, matching the supplied public entropy convention.
`Sres_TP_J_mol_K` uses an ideal gas at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, x0, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _vector(molar_mass_g_mol, length(x0), "molar_mass_g_mol"; positive=true)
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    iso = _isotherm(T, x0, p)
    eta = _select_root(iso, P, phase)
    eta === nothing &&
        return _failed_state(length(x0), "no converged mechanically stable density root")
    state = _lnphi(iso, P, eta, p)
    at = _alpha_T(T, state.rho, x0, p)
    z = state.Z
    h = R * T * (-T * at + z - 1.0)
    # A.47 distinguishes the two ideal-gas reference states:
    # s_res(T,P) = s_res(T,rho) + R*log(Z).
    # The public entropy column uses the same-density convention.
    s = R * (-T * at - state.a)
    s_tp = R * (-T * at - state.a + log(z))
    g = R * T * (state.a + z - 1.0 - log(z))
    rho_mol = state.rho / NUMBER_DENSITY_FACTOR
    ok = all(isfinite, (rho_mol, z, state.a, h, s, s_tp, g)) &&
         all(isfinite, state.lnphi)
    ok || return _failed_state(length(x0), "nonfinite thermodynamic property")
    return (rho_mol_m3=rho_mol,
            rho_kg_m3=rho_mol * sum(x0 .* masses) / 1000.0,
            Z=z, Ares_J_mol=R * T * state.a, Hres_J_mol=h,
            Sres_J_mol_K=s, Sres_TP_J_mol_K=s_tp,
            Gres_J_mol=g, lnphi=state.lnphi, eta=eta,
            P_Pa=P, converged=true, message="converged")
end

function _single(p, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

function _sat_sample(iso, P)
    roots = _roots(iso, P)
    length(roots) >= 2 || return nothing
    ev, el = first(roots), last(roots)
    el > ev * (1.0 + 1.0e-7) || return nothing
    av = _alpha(iso.pr, ev / iso.pr.q[4])
    al = _alpha(iso.pr, el / iso.pr.q[4])
    # Cancel log(P) analytically in the pure-fluid fugacity difference.
    f = al - av + (P / iso.scale) * (inv(el) - inv(ev)) + log(el / ev)
    return (f=f, etaL=el, etaV=ev)
end

# A parameterized pure-fluid coexistence solver also supplies binary endpoints
# and physically motivated initial estimates; it is not a parameter database.
function _pure_saturation(T, p)
    iso = _isotherm(T, [1.0], p)
    length(iso.turns) >= 2 || return nothing
    pmax = iso.scale * iso.turns[1] * _z(iso.pr, iso.turns[1])
    pmin = iso.scale * iso.turns[end] * _z(iso.pr, iso.turns[end])
    isfinite(pmax) && pmax > 0.0 && pmin < pmax || return nothing
    width = pmax - max(0.0, pmin)
    width > 0.0 || return nothing
    high = pmax - 1.0e-9 * width
    low = max(pmax * 1.0e-12, pmin + 1.0e-9 * width)
    low < high || return nothing
    elo = _sat_sample(iso, low)
    ehi = _sat_sample(iso, high)
    if pmin <= 0.0
        for iteration in 1:9
            elo !== nothing && elo.f >= 0.0 && break
            low *= 0.01
            elo = _sat_sample(iso, low)
        end
    end
    (elo === nothing || ehi === nothing) && return nothing
    elo.f >= 0.0 && ehi.f <= 0.0 || return nothing
    uleft, uright = log(low), log(high)
    for iteration in 1:100
        u = (uleft + uright) / 2.0
        P = exp(u)
        ev = _sat_sample(iso, P)
        ev === nothing && return nothing
        if abs(ev.f) < 2.0e-10
            return (P=P, etaL=ev.etaL, etaV=ev.etaV, iso=iso)
        end
        if ev.f > 0.0
            uleft = u
        else
            uright = u
        end
    end
    return nothing
end

function _volatility_estimate(T, p)
    sat = _pure_saturation(T, p)
    sat !== nothing && return sat.P
    # For supercritical components, extrapolate a lower-temperature saturation
    # pressure using its EOS latent heat. This only initializes the full EOS solve.
    for k in 1:8
        tref = T * 0.8^k
        sat = _pure_saturation(tref, p)
        sat === nothing && continue
        q3 = sat.iso.pr.q[4]
        rv, rl = sat.etaV / q3, sat.etaL / q3
        zv = sat.P / (sat.iso.scale * sat.etaV)
        zl = sat.P / (sat.iso.scale * sat.etaL)
        hv = R * tref * (-tref * _alpha_T(tref, rv, [1.0], p) + zv - 1.0)
        hl = R * tref * (-tref * _alpha_T(tref, rl, [1.0], p) + zl - 1.0)
        latent = max(hv - hl, R * tref)
        exponent = clamp((latent / R) * (inv(tref) - inv(T)), -50.0, 50.0)
        estimate = sat.P * exp(exponent)
        isfinite(estimate) && estimate > 0.0 && return estimate
    end
    pr = _prepare(T, [1.0], p)
    return 0.05 * R * T / (NUMBER_DENSITY_FACTOR * pr.q[4])
end

function _fractions(v)
    if v >= 0.0
        e = exp(-v)
        return [inv(1.0 + e), e / (1.0 + e)]
    else
        e = exp(v)
        return [e / (1.0 + e), inv(1.0 + e)]
    end
end

function _logsum(a, b)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

function _bubble_eval(T, x, p, liquid_iso, u, v)
    isfinite(u) && isfinite(v) && abs(u) < 650.0 && abs(v) < 680.0 ||
        return nothing
    P = exp(u)
    y = _fractions(v)
    liquid_roots = _roots(liquid_iso, P)
    isempty(liquid_roots) && return nothing
    el = last(liquid_roots)
    vapor_iso = _isotherm(T, y, p)
    vapor_roots = _roots(vapor_iso, P)
    isempty(vapor_roots) && return nothing
    ev = first(vapor_roots)
    liquid = _lnphi(liquid_iso, P, el, p)
    vapor = _lnphi(vapor_iso, P, ev, p)
    f = [log(x[i]) + liquid.lnphi[i] - log(y[i]) - vapor.lnphi[i] for i in 1:2]
    all(isfinite, f) || return nothing
    return (P=P, y=y, f=f, norm=maximum(abs.(f)),
            etaL=el, etaV=ev,
            rhoL=liquid.rho / NUMBER_DENSITY_FACTOR,
            rhoV=vapor.rho / NUMBER_DENSITY_FACTOR)
end

function _bubble_jacobian(T, x, p, iso, u, v, center)
    h = 1.0e-4
    columns = Vector{Vector{Float64}}()
    for k in 1:2
        du, dv = k == 1 ? (h, 0.0) : (0.0, h)
        plus = _bubble_eval(T, x, p, iso, u + du, v + dv)
        minus = _bubble_eval(T, x, p, iso, u - du, v - dv)
        if plus !== nothing && minus !== nothing
            push!(columns, (plus.f .- minus.f) ./ (2.0 * h))
        elseif plus !== nothing
            push!(columns, (plus.f .- center.f) ./ h)
        elseif minus !== nothing
            push!(columns, (center.f .- minus.f) ./ h)
        else
            return nothing
        end
    end
    a, c = columns[1]
    b, d = columns[2]
    all(isfinite, (a, b, c, d)) || return nothing
    return (a=a, b=b, c=c, d=d, det=a * d - b * c)
end

function _bubble_step(T, x, p, iso, u, v, du, dv, center)
    factor = max(1.0, abs(du) / 1.5, abs(dv) / 3.0)
    du /= factor
    dv /= factor
    for j in 0:13
        fraction = 0.5^j
        unew, vnew = u + fraction * du, v + fraction * dv
        trial = _bubble_eval(T, x, p, iso, unew, vnew)
        if trial !== nothing && trial.norm < center.norm * (1.0 - 1.0e-4 * fraction)
            return (u=unew, v=vnew, state=trial)
        end
    end
    return nothing
end

function _newton_bubble(T, x, p, iso, u, v)
    current = _bubble_eval(T, x, p, iso, u, v)
    current === nothing && return nothing
    for iteration in 1:70
        jac = _bubble_jacobian(T, x, p, iso, u, v, current)
        if current.norm <= 2.0e-8
            separated = current.rhoL > current.rhoV * (1.0 + 1.0e-4) &&
                        current.etaL > current.etaV * (1.0 + 1.0e-4)
            regular = jac !== nothing && abs(jac.det) > 1.0e-9
            if separated && regular
                return merge(current, (iterations=iteration,))
            end
            return nothing
        end
        move = nothing
        if jac !== nothing && abs(jac.det) > 1.0e-12
            f1, f2 = current.f
            du = (-jac.d * f1 + jac.b * f2) / jac.det
            dv = (jac.c * f1 - jac.a * f2) / jac.det
            if isfinite(du) && isfinite(dv)
                move = _bubble_step(T, x, p, iso, u, v, du, dv, current)
            end
        end
        if move === nothing
            # Damped successive substitution is a useful fallback when the
            # Newton pressure/composition Jacobian is poorly conditioned.
            l1 = log(current.y[1]) + current.f[1]
            l2 = log(current.y[2]) + current.f[2]
            du = _logsum(l1, l2)
            dv = current.f[1] - current.f[2]
            move = _bubble_step(T, x, p, iso, u, v, du, dv, current)
        end
        move === nothing && return nothing
        u, v, current = move.u, move.v, move.state
    end
    return nothing
end

function _failed_bubble(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point by equality of component fugacities.
Pure fluids and binary pure-component endpoints are also supported.
Unresolved, critical, and collapsed single-phase solutions return
`converged=false`, not a spurious coexistence result.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(x)
    _vector(molar_mass_g_mol, n, "molar_mass_g_mol"; positive=true)
    if n == 1 || any(z -> z == 0.0, x)
        component = argmax(x)
        sat = _pure_saturation(T, _single(p, component))
        sat === nothing &&
            return _failed_bubble(n, "no resolved pure-fluid coexistence at this temperature")
        factor = sat.iso.pr.q[4] * NUMBER_DENSITY_FACTOR
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.etaL / factor,
                rho_vapor_mol_m3=sat.etaV / factor,
                converged=true, message="pure-component coexistence")
    end
    liquid_iso = _isotherm(T, x, p)
    estimates = [_volatility_estimate(T, _single(p, i)) for i in 1:2]
    l1 = log(x[1]) + log(estimates[1])
    l2 = log(x[2]) + log(estimates[2])
    u0, v0 = _logsum(l1, l2), l1 - l2
    starts = Tuple{Float64, Float64}[]
    for factor in (1.0, 0.25, 4.0, 0.0625, 16.0, 0.015625, 64.0)
        push!(starts, (u0 + log(factor), v0))
    end
    for composition in (0.02, 0.25, 0.5, 0.75, 0.98)
        v = log(composition) - log1p(-composition)
        push!(starts, (u0, v))
        push!(starts, (u0 - log(4.0), v))
    end
    for (u, v) in starts
        solution = _newton_bubble(T, x, p, liquid_iso, u, v)
        solution === nothing && continue
        return (P_Pa=solution.P, y_vapor=solution.y,
                rho_liquid_mol_m3=solution.rhoL,
                rho_vapor_mol_m3=solution.rhoV,
                fugacity_log_residual=solution.f,
                iterations=solution.iterations,
                converged=true, message="converged distinct liquid and vapor phases")
    end
    return _failed_bubble(n, "no distinct bubble point converged from the bounded set of starts")
end

end