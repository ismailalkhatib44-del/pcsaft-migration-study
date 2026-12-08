module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = Float64(pi) / (3.0 * sqrt(2.0))
const ETA_UPPER = ETA_MAX * (1.0 - 1.0e-11)

# Full-precision coefficients from the supplied Gross Fortran.
# Rows correspond to powers eta^0 through eta^6.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991,  0.18605311591713,  0.45278428063920),
    (2.68613478913903, -2.50300472586548,  0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

# The factors in the Fortran assignments are applied here exactly once.
const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690 * 2.0, 0.34975477607218 * 2.0, -0.12787874908050 * 2.0),
    (-1.33419498282114 * 3.0, 1.29752244631769 * 3.0, -3.05195205099107 * 3.0),
    (-5.25089420371162 * 4.0, -4.30386791194303 * 4.0, 5.16051899359931 * 4.0),
    (5.37112827253230 * 5.0, 38.5344528930499 * 5.0, -7.76088601041257 * 5.0),
    (34.4252230677698 * 6.0, -26.9710769414608 * 6.0, 15.6044623461691 * 6.0),
    (-50.8003365888685 * 7.0, -23.6010990650801 * 7.0, -4.23812936930675 * 7.0)
)

# A scalar value and its first and second derivatives in one direction.
# Keeping this implementation private avoids any dependency on an AD package.
struct _Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

_Jet(x::Real) = _Jet(Float64(x), 0.0, 0.0)

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::_Jet, b::Real) = _Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, -a.d, -a.dd)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = _Jet(a.v - b, a.d, a.dd)
Base.:-(a::Real, b::_Jet) = _Jet(a) - b

Base.:*(a::_Jet, b::_Jet) = _Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd
)
Base.:*(a::_Jet, b::Real) = _Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet)
    r = inv(a.v)
    return _Jet(r, -a.d * r^2, 2.0 * a.d^2 * r^3 - a.dd * r^2)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = _Jet(a.v / b, a.d / b, a.dd / b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0)
    n < 0 && return inv(a)^(-n)
    result = _Jet(1.0)
    factor = a
    k = n
    while k > 0
        if isodd(k)
            result = result * factor
        end
        k = k ÷ 2
        if k > 0
            factor = factor * factor
        end
    end
    return result
end

function Base.exp(a::_Jet)
    e = exp(a.v)
    return _Jet(e, e * a.d, e * (a.dd + a.d^2))
end

function Base.log(a::_Jet)
    return _Jet(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
end

function Base.log1p(a::_Jet)
    w = 1.0 + a.v
    return _Jet(log1p(a.v), a.d / w, a.dd / w - (a.d / w)^2)
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    result = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$label must contain real numbers convertible to Float64"))
    end
    all(isfinite, result) || throw(ArgumentError("$label must contain finite values"))
    return result
end

function _positive_scalar(value, label)
    value isa Real || throw(ArgumentError("$label must be a real scalar"))
    f = Float64(value)
    (isfinite(f) && f > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return f
end

function _model(m, sigma_A, epsilon_K, kij)
    mv = _vector(m, "m")
    sv = _vector(sigma_A, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    n = length(mv)
    (n == 1 || n == 2) ||
        throw(ArgumentError("one or two components are supported"))
    (length(sv) == n && length(ev) == n) ||
        throw(ArgumentError("parameter vectors must have the same length"))
    all(z -> z > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z >= 0.0, ev) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kv = try
        Float64.(Matrix(kij))
    catch
        throw(ArgumentError("kij must contain real numbers convertible to Float64"))
    end
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = k
            kv[j, i] = k
        end
    end
    p1 = zeros(n, n)
    p2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = 0.5 * sv[i] + 0.5 * sv[j]
        eij = sqrt(ev[i]) * sqrt(ev[j]) * (1.0 - kv[i, j])
        scale = mv[i] * mv[j] * sij^3
        p1[i, j] = scale * eij
        p2[i, j] = scale * eij^2
    end
    (all(isfinite, p1) && all(isfinite, p2)) ||
        throw(ArgumentError("component parameters overflow the numerical representation"))
    return _Model(mv, sv, ev, p1, p2)
end

function _composition(x, n)
    xv = _vector(x, "x")
    length(xv) == n || throw(ArgumentError("composition has incorrect length"))
    all(z -> z >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xv)
    (isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xv ./ total
end

function _masses(molar_mass_g_mol, n)
    mw = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mw) == n || throw(ArgumentError("molar mass vector has incorrect length"))
    all(z -> z > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive"))
    return mw
end

# Reduced residual Helmholtz energy Ares/(N k T).
# rho is mol/m^3. This function deliberately does not normalize x:
# composition differentiation requires independent mole fractions.
function _alpha(T, rho, x, model::_Model)
    n = length(model.m)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]

    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        xm = x[i] * model.m[i]
        q0 = q0 + xm
        q1 = q1 + xm * d[i]
        q2 = q2 + xm * d[i]^2
        q3 = q3 + xm * d[i]^3
    end

    number_density = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * number_density * q3
    w = 1.0 - eta
    zeta2 = eta * q2 / q3

    # A.6 rearranged using density-independent moment ratios.
    # There is no division by rho or eta, including at rho = 0.
    b = q2^3 / (q0 * q3^2)
    ahs = (3.0 * q1 * q2 / (q0 * q3)) * eta / w +
          b * eta / w^2 + (b - 1.0) * log1p(-eta)

    achain = 0.0
    for i in 1:n
        dij = 0.5 * d[i]
        gminusone = eta / w + 3.0 * dij * zeta2 / w^2 +
                    2.0 * (dij * zeta2)^2 / w^3
        achain = achain -
                 x[i] * (model.m[i] - 1.0) * log1p(gminusone)
    end

    f1 = 1.0 - 1.0 / q0
    f2 = f1 * (1.0 - 2.0 / q0)
    integral1 = 0.0
    integral2 = 0.0
    for k in 7:-1:1
        ak = AP[k][1] + f1 * AP[k][2] + f2 * AP[k][3]
        bk = BP[k][1] + f1 * BP[k][2] + f2 * BP[k][3]
        integral1 = integral1 * eta + ak
        integral2 = integral2 * eta + bk
    end

    # The reciprocal is essential: the printed RHS of A.11 omits it.
    c1 = inv(1.0 + q0 * (8.0 * eta - 2.0 * eta^2) / w^4 +
             (1.0 - q0) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (w * (2.0 - eta))^2)

    sum1 = 0.0
    sum2 = 0.0
    for i in 1:n, j in 1:n
        xx = x[i] * x[j]
        sum1 = sum1 + xx * model.pair1[i, j]
        sum2 = sum2 + xx * model.pair2[i, j]
    end

    adisp = -2.0 * pi * number_density * integral1 * sum1 / T -
            pi * number_density * q0 * c1 * integral2 * sum2 / (T * T)
    return q0 * ahs + achain + adisp
end

function _rho_per_eta(T, x, model::_Model)
    q3 = 0.0
    for i in eachindex(x)
        d = model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        q3 += x[i] * model.m[i] * d^3
    end
    return inv((pi / 6.0) * NUMBER_DENSITY_FACTOR * q3)
end

function _raw(T, rho, x, model::_Model)
    a = _alpha(T, _Jet(rho, 1.0, 0.0), x, model)
    z = 1.0 + rho * a.d
    pressure = rho * R * T * z
    derivative = R * T * (1.0 + 2.0 * rho * a.d + rho^2 * a.dd)
    return (alpha=a.v, Z=z, P=pressure, dp=derivative)
end

function _fugacity(T, rho, x, model::_Model)
    q = _raw(T, rho, x, model)
    (all(isfinite, (q.alpha, q.Z, q.P, q.dp)) && q.Z > 0.0 && q.P > 0.0) ||
        throw(DomainError(rho, "fugacity requires finite positive pressure and Z"))
    n = length(x)
    gradient = zeros(n)
    for k in 1:n
        xx = [_Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        gradient[k] = _alpha(T, rho, xx, model).d
    end
    projection = sum(x .* gradient)
    common = q.alpha + q.Z - 1.0 - projection - log(q.Z)
    lnphi = gradient .+ common
    all(isfinite, lnphi) || throw(DomainError(rho, "nonfinite fugacity coefficient"))
    return (alpha=q.alpha, Z=q.Z, P=q.P, dp=q.dp, lnphi=lnphi)
end

function _properties(T, rho, x, model, mw)
    q = _fugacity(T, rho, x, model)
    aT = _alpha(_Jet(T, 1.0, 0.0), rho, x, model).d
    ares = R * T * q.alpha
    hres = R * T * (-T * aT + q.Z - 1.0)
    sres_rho = R * (-q.alpha - T * aT)
    sres_tp = sres_rho + R * log(q.Z)
    gres_tp = R * T * (q.alpha + q.Z - 1.0 - log(q.Z))
    mass_density = rho * sum(x .* mw) / 1000.0
    all(isfinite, (ares, hres, sres_rho, sres_tp, gres_tp, mass_density)) ||
        throw(DomainError(rho, "nonfinite residual property"))
    return (
        rho_mol_m3=rho,
        P_Pa=q.P,
        Z=q.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres_rho,
        Sres_TP_J_mol_K=sres_tp,
        Gres_TP_J_mol=gres_tp,
        rho_mass_kg_m3=mass_density,
        lnphi=q.lnphi,
        dP_drho=q.dp,
        converged=true,
        message=""
    )
end

struct _Branch
    lo::Float64
    hi::Float64
    plo::Float64
    phi::Float64
end

struct _Curve
    T::Float64
    x::Vector{Float64}
    model::_Model
    scale::Float64
    branches::Vector{_Branch}
end

function _bisect_zero(f, a, b, fa, fb)
    for iteration in 1:90
        c = 0.5 * (a + b)
        (c == a || c == b) && return c
        fc = f(c)
        isfinite(fc) || return c
        fc == 0.0 && return c
        if signbit(fc) == signbit(fa)
            a = c
            fa = fc
        else
            b = c
            fb = fc
        end
    end
    return 0.5 * (a + b)
end

function _minimum_location(f, a, b)
    golden = (sqrt(5.0) - 1.0) / 2.0
    c = b - golden * (b - a)
    d = a + golden * (b - a)
    fc = f(c)
    fd = f(d)
    for iteration in 1:48
        if fc < fd
            b = d
            d = c
            fd = fc
            c = b - golden * (b - a)
            fc = f(c)
        else
            a = c
            c = d
            fc = fd
            d = a + golden * (b - a)
            fd = f(d)
        end
    end
    return 0.5 * (a + b)
end

# Find monotone, mechanically stable portions of an isotherm.
# A logarithmic dilute grid and a dense linear grid are supplemented by
# minimization of sampled slope minima to resolve narrow spinodal loops.
function _curve(T, x, model::_Model)
    scale = _rho_per_eta(T, x, model)
    branches = _Branch[]
    if !(isfinite(scale) && scale > 0.0)
        return _Curve(T, copy(x), model, scale, branches)
    end

    grid = vcat(
        [0.0],
        10.0 .^ collect(range(-16.0, log10(0.02), length=96)),
        collect(range(0.02, ETA_UPPER, length=321))
    )
    sort!(grid)
    unique!(grid)
    slope(eta) = _raw(T, eta * scale, x, model).dp
    slopes = [slope(e) for e in grid]

    additions = Float64[]
    for i in 2:(length(grid) - 1)
        left, center, right = slopes[i - 1], slopes[i], slopes[i + 1]
        if all(isfinite, (left, center, right)) &&
           center > 0.0 && center < left && center < right
            push!(additions, _minimum_location(slope, grid[i - 1], grid[i + 1]))
        end
    end
    if !isempty(additions)
        append!(grid, additions)
        sort!(grid)
        unique!(grid)
        slopes = [slope(e) for e in grid]
    end

    spinodals = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        if !(isfinite(fa) && isfinite(fb))
            continue
        end
        if fa == 0.0 && a > 0.0
            push!(spinodals, a)
        end
        if fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb)
            push!(spinodals, _bisect_zero(slope, a, b, fa, fb))
        end
    end
    sort!(spinodals)
    unique!(spinodals)
    bounds = vcat([0.0], spinodals, [ETA_UPPER])
    for i in 1:(length(bounds) - 1)
        a, b = bounds[i], bounds[i + 1]
        b > a || continue
        smid = slope(0.5 * (a + b))
        if isfinite(smid) && smid > 0.0
            pa = _raw(T, a * scale, x, model).P
            pb = _raw(T, b * scale, x, model).P
            if isfinite(pa) && isfinite(pb) && pb > pa
                push!(branches, _Branch(a, b, pa, pb))
            end
        end
    end
    return _Curve(T, copy(x), model, scale, branches)
end

function _root_on_branch(curve::_Curve, branch::_Branch, pressure)
    (branch.plo <= pressure <= branch.phi) || return nothing
    a = branch.lo
    b = branch.hi
    if a == 0.0
        eta = pressure / (R * curve.T * curve.scale)
    else
        eta = a + (b - a) * (pressure - branch.plo) / (branch.phi - branch.plo)
    end
    if !(a < eta < b)
        eta = 0.5 * (a + b)
    end
    tolerance = max(1.0e-7, 1.0e-10 * pressure)

    for iteration in 1:110
        rho = eta * curve.scale
        q = _raw(curve.T, rho, curve.x, curve.model)
        all(isfinite, (q.P, q.Z, q.alpha, q.dp)) || return nothing
        f = q.P - pressure
        if abs(f) <= tolerance && rho > 0.0 && q.dp >= 0.0 &&
           q.Z > 0.0 && q.P > 0.0
            return (rho=rho, eta=eta, P=q.P, Z=q.Z, alpha=q.alpha, dp=q.dp)
        end
        if f < 0.0
            a = eta
        else
            b = eta
        end
        derivative = q.dp * curve.scale
        trial = derivative > 0.0 ? eta - f / derivative : NaN
        if !(isfinite(trial) && a < trial < b) ||
           abs(trial - eta) > 0.8 * (b - a)
            trial = 0.5 * (a + b)
        end
        trial == eta && return nothing
        eta = trial
    end
    return nothing
end

function _roots(curve::_Curve, pressure)
    roots = NamedTuple[]
    for branch in curve.branches
        root = _root_on_branch(curve, branch, pressure)
        root === nothing || push!(roots, root)
    end
    sort!(roots, by=r -> r.rho)
    result = NamedTuple[]
    for root in roots
        if isempty(result) ||
           abs(root.rho - result[end].rho) > 1.0e-9 * max(root.rho, 1.0)
            push!(result, root)
        end
    end
    return result
end

function _state_failure(n, pressure, message)
    return (
        rho_mol_m3=NaN,
        P_Pa=pressure,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN,
        Gres_TP_J_mol=NaN,
        rho_mass_kg_m3=NaN,
        lnphi=fill(NaN, n),
        dP_drho=NaN,
        converged=false,
        message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at fixed molar density.
Returns `P_Pa`, total `Z`, `Ares_J_mol`, and `converged`.
Zero density is allowed. A mechanically unstable fixed-density point may
have negative pressure; convergence here means successful EOS evaluation.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be a real scalar"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    model = _model(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(model.m))
    scale = _rho_per_eta(T, xv, model)
    eta = rho / scale
    (isfinite(eta) && 0.0 <= eta < ETA_MAX) ||
        throw(ArgumentError("density is outside the physical packing-fraction domain"))
    q = _raw(T, rho, xv, model)
    ares = R * T * q.alpha
    success = all(isfinite, (q.P, q.Z, ares))
    return (
        P_Pa=success ? q.P : NaN,
        Z=success ? q.Z : NaN,
        Ares_J_mol=success ? ares : NaN,
        converged=success,
        message=success ? "" : "nonfinite EOS evaluation"
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous state. `phase` is "stable", "vapor", or "liquid".
Stable selection minimizes Gibbs energy among mechanically stable density
roots at the specified composition. It is not a mixture flash calculation.

`Sres_J_mol_K` is relative to an ideal gas at the same T and density, matching
the supplied public table. `Sres_TP_J_mol_K` uses the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_scalar(T_K, "T_K")
    pressure = _positive_scalar(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xv = _composition(x, n)
    mw = _masses(molar_mass_g_mol, n)
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    selection = lowercase(strip(String(phase)))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    curve = _curve(T, xv, model)
    roots = _roots(curve, pressure)
    isempty(roots) &&
        return _state_failure(n, pressure, "no mechanically stable density root converged")

    index = if selection == "vapor"
        1
    elseif selection == "liquid"
        length(roots)
    else
        argmin([r.alpha + r.Z - 1.0 - log(r.Z) for r in roots])
    end
    try
        return _properties(T, roots[index].rho, xv, model, mw)
    catch err
        if err isa DomainError || err isa OverflowError
            return _state_failure(n, pressure, "residual-property evaluation failed")
        end
        rethrow()
    end
end

# Equal-composition coexistence also supplies useful bubble initial guesses.
# Only pure-composition calls interpret this result directly as saturation.
function _sat_value(curve, pressure)
    length(curve.branches) >= 2 || return nothing
    vapor = _root_on_branch(curve, first(curve.branches), pressure)
    liquid = _root_on_branch(curve, last(curve.branches), pressure)
    (vapor === nothing || liquid === nothing) && return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-4) || return nothing
    gv = vapor.alpha + vapor.Z - 1.0 - log(vapor.Z)
    gl = liquid.alpha + liquid.Z - 1.0 - log(liquid.Z)
    f = gl - gv
    isfinite(f) || return nothing
    return (f=f, P=pressure, rhoL=liquid.rho, rhoV=vapor.rho)
end

function _saturation(curve::_Curve)
    length(curve.branches) >= 2 || return nothing
    gas = first(curve.branches)
    liquid = last(curve.branches)
    upper = min(gas.phi, liquid.phi)
    lower = max(gas.plo, liquid.plo, 0.0)
    (isfinite(upper) && upper > lower && upper > 0.0) || return nothing
    upper *= 1.0 - 1.0e-9
    lower = lower > 0.0 ? lower * (1.0 + 1.0e-9) : max(upper * 1.0e-12, 1.0e-6)
    lower < upper || return nothing

    previous = nothing
    previous_logp = 0.0
    for logp in range(log(lower), log(upper), length=48)
        current = _sat_value(curve, exp(logp))
        current === nothing && continue
        abs(current.f) <= 2.0e-9 && return current
        if previous !== nothing && signbit(current.f) != signbit(previous.f)
            a = previous_logp
            b = Float64(logp)
            fa = previous.f
            best = abs(previous.f) < abs(current.f) ? previous : current
            for iteration in 1:90
                mid = 0.5 * (a + b)
                trial = _sat_value(curve, exp(mid))
                trial === nothing && return nothing
                if abs(trial.f) < abs(best.f)
                    best = trial
                end
                abs(trial.f) <= 2.0e-9 && return trial
                if signbit(trial.f) == signbit(fa)
                    a = mid
                    fa = trial.f
                else
                    b = mid
                end
                if b - a < 2.0e-12
                    break
                end
            end
            return abs(best.f) <= 1.0e-7 ? best : nothing
        end
        previous = current
        previous_logp = Float64(logp)
    end
    return nothing
end

function _binary_fractions(logit)
    if logit >= 0.0
        a = exp(-logit)
        return [1.0 / (1.0 + a), a / (1.0 + a)]
    else
        a = exp(logit)
        return [a / (1.0 + a), 1.0 / (1.0 + a)]
    end
end

# u = (log(rho_liquid), log(rho_vapor), log(y1/y2)).
function _bubble_residual(u, T, x, model)
    all(isfinite, u) || return nothing
    maximum(abs.(u)) <= 700.0 || return nothing
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    rhoL > rhoV * (1.0 + 1.0e-6) || return nothing
    y = _binary_fractions(u[3])
    (rhoL / _rho_per_eta(T, x, model) < ETA_UPPER &&
     rhoV / _rho_per_eta(T, y, model) < ETA_UPPER) || return nothing

    lraw = _raw(T, rhoL, x, model)
    vraw = _raw(T, rhoV, y, model)
    if !(all(isfinite, (lraw.P, vraw.P, lraw.dp, vraw.dp)) &&
         lraw.P > 0.0 && vraw.P > 0.0 &&
         lraw.dp > 0.0 && vraw.dp > 0.0)
        return nothing
    end

    liquid = _fugacity(T, rhoL, x, model)
    vapor = _fugacity(T, rhoV, y, model)
    residual = [
        log(liquid.P) - log(vapor.P),
        log(x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    ]
    all(isfinite, residual) || return nothing
    return (
        r=residual, rhoL=rhoL, rhoV=rhoV, y=y,
        PL=liquid.P, PV=vapor.P
    )
end

function _bubble_newton(initial, T, x, model)
    u = copy(initial)
    current = _bubble_residual(u, T, x, model)
    current === nothing && return nothing

    for iteration in 1:75
        error = norm(current.r, Inf)
        error < 2.0e-9 && return current
        jacobian = zeros(3, 3)
        h = 1.0e-5
        for k in 1:3
            up = copy(u)
            um = copy(u)
            up[k] += h
            um[k] -= h
            plus = _bubble_residual(up, T, x, model)
            minus = _bubble_residual(um, T, x, model)
            if plus !== nothing && minus !== nothing
                jacobian[:, k] = (plus.r - minus.r) / (2.0 * h)
            elseif plus !== nothing
                jacobian[:, k] = (plus.r - current.r) / h
            elseif minus !== nothing
                jacobian[:, k] = (current.r - minus.r) / h
            else
                return nothing
            end
        end
        all(isfinite, jacobian) || return nothing
        step = try
            -(jacobian \ current.r)
        catch err
            if err isa SingularException || err isa LinearAlgebra.LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        factor = min(
            1.0,
            1.2 / max(abs(step[1]), abs(step[2]), 1.0e-30),
            3.0 / max(abs(step[3]), 1.0e-30)
        )
        step .*= factor
        accepted = false
        damping = 1.0
        for line_iteration in 1:25
            trial_u = u + damping * step
            trial = _bubble_residual(trial_u, T, x, model)
            if trial !== nothing &&
               norm(trial.r, Inf) < error * (1.0 - 1.0e-4 * damping)
                u = trial_u
                current = trial
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return norm(current.r, Inf) < 5.0e-8 ? current : nothing
end

function _bubble_failure(n, message)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        residual=NaN,
        message=message
    )
end

function _finish_bubble(candidate, liquid_curve, T, x, model)
    candidate.rhoL > candidate.rhoV * (1.0 + 1.0e-4) || return nothing
    pressure = exp(0.5 * (log(candidate.PL) + log(candidate.PV)))
    y = candidate.y ./ sum(candidate.y)
    liquid_roots = _roots(liquid_curve, pressure)
    vapor_roots = _roots(_curve(T, y, model), pressure)
    (isempty(liquid_roots) || isempty(vapor_roots)) && return nothing
    rhoL = last(liquid_roots).rho
    rhoV = first(vapor_roots).rho
    rhoL > rhoV * (1.0 + 1.0e-4) || return nothing
    (abs(log(rhoL / candidate.rhoL)) < 1.0e-5 &&
     abs(log(rhoV / candidate.rhoV)) < 1.0e-5) || return nothing

    liquid = _fugacity(T, rhoL, x, model)
    vapor = _fugacity(T, rhoV, y, model)
    residual = max(
        abs(log(liquid.P / pressure)),
        abs(log(vapor.P / pressure)),
        maximum(abs.(log.(x) + liquid.lnphi - log.(y) - vapor.lnphi))
    )
    residual < 1.0e-7 || return nothing
    return (
        P_Pa=pressure,
        y_vapor=y,
        rho_liquid_mol_m3=rhoL,
        rho_vapor_mol_m3=rhoV,
        converged=true,
        residual=residual,
        message=""
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a binary isothermal bubble point by pressure and component-fugacity
equality. Pure fluids and pure-composition endpoints use a saturation solver.
A failure to establish distinct coexisting phases returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)
    liquid_curve = _curve(T, x, model)
    isempty(liquid_curve.branches) &&
        return _bubble_failure(n, "no admissible liquid isotherm")

    if count(z -> z > 0.0, x) == 1
        sat = _saturation(liquid_curve)
        sat === nothing &&
            return _bubble_failure(n, "no distinct pure-fluid saturation solution converged")
        liquid = _fugacity(T, sat.rhoL, x, model)
        vapor = _fugacity(T, sat.rhoV, x, model)
        active = findfirst(z -> z > 0.0, x)
        residual = max(
            abs(liquid.lnphi[active] - vapor.lnphi[active]),
            abs(log(liquid.P / sat.P)),
            abs(log(vapor.P / sat.P))
        )
        residual < 1.0e-7 ||
            return _bubble_failure(n, "pure-fluid coexistence residual is too large")
        return (
            P_Pa=sat.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rhoL,
            rho_vapor_mol_m3=sat.rhoV,
            converged=true,
            residual=residual,
            message=""
        )
    end

    # Initial guesses use only this EOS and the supplied parameters.
    pressure_scale = R * T * liquid_curve.scale
    pressures = [pressure_scale * 10.0^k for k in -8:1]
    pure_pressures = fill(NaN, n)
    for i in 1:n
        pure_x = zeros(n)
        pure_x[i] = 1.0
        sat = _saturation(_curve(T, pure_x, model))
        if sat !== nothing
            pure_pressures[i] = sat.P
            push!(pressures, sat.P)
            push!(pressures, x[i] * sat.P)
        end
    end
    if all(isfinite, pure_pressures)
        estimate = sum(x .* pure_pressures)
        append!(pressures, [0.5 * estimate, estimate, 2.0 * estimate])
    end
    congruent = _saturation(liquid_curve)
    if congruent !== nothing
        append!(pressures, [0.5 * congruent.P, congruent.P, 2.0 * congruent.P])
    end
    for branch in liquid_curve.branches
        branch.plo > 0.0 && push!(pressures, 1.01 * branch.plo)
        branch.phi > 0.0 && append!(pressures, [0.5 * branch.phi, 0.95 * branch.phi])
    end
    filter!(p -> isfinite(p) && p > 0.0, pressures)
    sort!(pressures)
    unique!(pressures)

    fixed_y = unique([
        clamp(x[1], 1.0e-12, 1.0 - 1.0e-12),
        0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999
    ])
    vapor_cache = Dict{Float64,_Curve}()
    seeds = Tuple{Float64,Vector{Float64}}[]

    for pressure in pressures
        liquid_roots = _roots(liquid_curve, pressure)
        isempty(liquid_roots) && continue
        rhoL = last(liquid_roots).rho
        liquid = _fugacity(T, rhoL, x, model)
        logs = log.(x) + liquid.lnphi
        weights = exp.(logs .- maximum(logs))
        estimate_y = clamp(weights[1] / sum(weights), 1.0e-12, 1.0 - 1.0e-12)
        ys = unique(vcat(fixed_y, [estimate_y, 0.5 * (estimate_y + x[1])]))

        for y1 in ys
            y1 = clamp(y1, 1.0e-12, 1.0 - 1.0e-12)
            logit = log(y1) - log1p(-y1)
            y = _binary_fractions(logit)
            vapor_curve = get!(vapor_cache, y1) do
                _curve(T, y, model)
            end
            vapor_roots = _roots(vapor_curve, pressure)
            isempty(vapor_roots) && continue
            rhoV = first(vapor_roots).rho
            rhoL > rhoV * (1.0 + 1.0e-4) || continue
            initial = [log(rhoL), log(rhoV), logit]
            value = _bubble_residual(initial, T, x, model)
            value === nothing && continue
            # Prefer well-separated phases over nearly homogeneous guesses.
            penalty = rhoL / rhoV < 1.01 ? 10.0 : 0.0
            push!(seeds, (norm(value.r, Inf) + penalty, initial))
        end
    end

    sort!(seeds, by=s -> s[1])
    for index in 1:min(length(seeds), 64)
        candidate = _bubble_newton(seeds[index][2], T, x, model)
        candidate === nothing && continue
        result = _finish_bubble(candidate, liquid_curve, T, x, model)
        result === nothing || return result
    end
    return _bubble_failure(n, "no distinct binary bubble solution passed the equilibrium checks")
end

end # module PCSAFT