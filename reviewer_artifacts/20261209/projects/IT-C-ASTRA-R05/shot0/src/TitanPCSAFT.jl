module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R

"""
Molar gas constant in J/(mol K), as required by the submission contract.
"""
const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const COMPLEX_STEP = 1.0e-20
const ETA_MAX = 0.9999999

# Rows correspond to polynomial powers 0:6; columns to the three
# chain-length coefficients. Gross and Sadowski (2001), Table 1,
# as reproduced in the supplied Titan source.
const A_COEFFICIENTS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)

const B_COEFFICIENTS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# Read-only after module initialization. The logarithmic portion resolves
# dilute extrema, and the final points approach the packing singularity.
const DENSITY_GRID = sort!(unique!(vcat(
    [0.0],
    10.0 .^ collect(range(-12.0, -2.0; length=48)),
    collect(range(0.01, 0.99; length=301)),
    [0.995, 0.999, 0.9999, 0.99999, ETA_MAX],
)))

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

function _positive_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    result = Float64(value)
    isfinite(result) && result > 0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return result
end

function _real_vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(z -> z isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(value))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _parameters(T, x, m, sigma, energy, kij)
    temperature = _positive_scalar(T, "T_K")
    composition = _real_vector(x, "x")
    n = length(composition)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    segments = _real_vector(m, "m")
    diameters = _real_vector(sigma, "sigma_A")
    energies = _real_vector(energy, "epsilon_K")
    all(length(v) == n for v in (segments, diameters, energies)) ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(z -> z > 0, segments) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(z -> z > 0, diameters) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(z -> z >= 0, energies) ||
        throw(ArgumentError("segment energies must be nonnegative"))
    all(z -> z >= 0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(composition)
    isfinite(sx) && sx > 0 && abs(sx - 1) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-10"))
    composition ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))
    all(z -> z isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    interaction = Float64.(collect(kij))
    all(isfinite, interaction) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(interaction[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        interaction[i, i] = 0.0
        for j in (i + 1):n
            scale = max(1.0, abs(interaction[i, j]), abs(interaction[j, i]))
            abs(interaction[i, j] - interaction[j, i]) <= 1.0e-12 * scale ||
                throw(ArgumentError("kij must be symmetric"))
            average = (interaction[i, j] + interaction[j, i]) / 2
            interaction[i, j] = average
            interaction[j, i] = average
        end
    end
    return (
        T=temperature,
        x=composition,
        m=segments,
        sigma=diameters,
        energy=energies,
        kij=interaction,
    )
end

function _masses(molar_mass, n)
    result = _real_vector(molar_mass, "molar_mass_g_mol")
    length(result) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(z -> z > 0, result) ||
        throw(ArgumentError("molar masses must be positive"))
    return result
end

# This kernel deliberately accepts complex T and unconstrained complex x.
# Public input validation and normalization occur outside the kernel.
# Consequently composition derivatives hold total molar density fixed.
function _kernel(p, x, T)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.energy[i] / T))
         for i in 1:n]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    a = ntuple(i -> A_COEFFICIENTS[i][1] +
                     f1 * A_COEFFICIENTS[i][2] +
                     f2 * A_COEFFICIENTS[i][3], 7)
    b = ntuple(i -> B_COEFFICIENTS[i][1] +
                     f1 * B_COEFFICIENTS[i][2] +
                     f2 * B_COEFFICIENTS[i][3], 7)

    dispersion1 = zero(T + x[1])
    dispersion2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.energy[i] * p.energy[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        dispersion1 += weight * eij
        dispersion2 += weight * eij^2
    end

    return (
        mbar=s0,
        d=d,
        chain=[x[i] * (p.m[i] - 1) for i in 1:n],
        ratio12=s1 * s2 / (s0 * s3),
        ratio222=s2^3 / (s0 * s3^2),
        ratio23=s2 / s3,
        volume=(pi / 6) * NUMBER_DENSITY_FACTOR * s3,
        a=a,
        b=b,
        dispersion1=dispersion1,
        dispersion2=dispersion2,
    )
end

# Return I(eta) and d[eta I(eta)]/deta, using Horner evaluation.
function _integral(coefficients, eta)
    integral = coefficients[7]
    derivative = 7 * coefficients[7]
    for j in 6:-1:1
        integral = integral * eta + coefficients[j]
        derivative = derivative * eta + j * coefficients[j]
    end
    return integral, derivative
end

# Dimensionless residual Helmholtz energy and full compressibility factor.
# Moment ratios eliminate divisions by eta, retaining the exact zero-density
# limit and avoiding cancellation of singular-looking dilute terms.
function _az_eta(eta, c)
    q = 1 - eta
    zeta2 = eta * c.ratio23
    ahs = 3 * eta * c.ratio12 / q +
          eta * c.ratio222 / q^2 +
          (c.ratio222 - 1) * log1p(-eta)
    Zhs = eta / q +
          3 * eta * c.ratio12 / q^2 +
          eta^2 * (3 - eta) * c.ratio222 / q^3
    ahc = c.mbar * ahs
    Zhc = c.mbar * Zhs

    for i in eachindex(c.d)
        halfd = c.d[i] / 2
        gminus1 = eta / q +
                  halfd * 3 * zeta2 / q^2 +
                  halfd^2 * 2 * zeta2^2 / q^3
        g = 1 + gminus1
        rhodg = eta / q^2 +
                halfd * (3 * zeta2 / q^2 + 6 * zeta2 * eta / q^3) +
                halfd^2 * (4 * zeta2^2 / q^3 +
                           6 * zeta2^2 * eta / q^4)
        ahc -= c.chain[i] * log1p(gminus1)
        Zhc -= c.chain[i] * rhodg / g
    end

    I1, J1 = _integral(c.a, eta)
    I2, J2 = _integral(c.b, eta)
    C1 = inv(1 +
             c.mbar * (8 * eta - 2 * eta^2) / q^4 +
             (1 - c.mbar) *
             (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (q^2 * (2 - eta)^2))
    C2 = -C1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / q^5 +
        (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (q^3 * (2 - eta)^3)
    )

    number_density = eta / c.volume * NUMBER_DENSITY_FACTOR
    adisp = -2 * pi * number_density * I1 * c.dispersion1 -
            pi * number_density * c.mbar * C1 * I2 * c.dispersion2
    Zdisp = -2 * pi * number_density * J1 * c.dispersion1 -
            pi * number_density * c.mbar *
            (C1 * J2 + C2 * eta * I2) * c.dispersion2
    return (a=ahc + adisp, Z=1 + Zhc + Zdisp)
end

_reduced_pressure(eta, c) = eta * _az_eta(eta, c).Z

# d(eta Z)/deta, proportional to the isothermal pressure derivative.
function _slope(eta, c)
    z = complex(eta, COMPLEX_STEP)
    return imag(_reduced_pressure(z, c)) / COMPLEX_STEP
end

function _bisect(f, left, right)
    fl = f(left)
    fr = f(right)
    isfinite(fl) && isfinite(fr) ||
        throw(ConvergenceError("nonfinite root bracket"))
    fl == 0 && return left
    fr == 0 && return right
    signbit(fl) != signbit(fr) ||
        throw(ConvergenceError("root is not bracketed"))
    for iteration in 1:110
        middle = left + (right - left) / 2
        fm = f(middle)
        isfinite(fm) ||
            throw(ConvergenceError("nonfinite value during bisection"))
        if fm == 0 || middle == left || middle == right
            return middle
        end
        if signbit(fm) == signbit(fl)
            left = middle
            fl = fm
        else
            right = middle
        end
    end
    return left + (right - left) / 2
end

function _golden_minimum(f, left, right)
    ratio = (sqrt(5.0) - 1) / 2
    u = right - ratio * (right - left)
    v = left + ratio * (right - left)
    fu = f(u)
    fv = f(v)
    for iteration in 1:65
        if fu < fv
            right = v
            v = u
            fv = fu
            u = right - ratio * (right - left)
            fu = f(u)
        else
            left = u
            u = v
            fu = fv
            v = left + ratio * (right - left)
            fv = f(v)
        end
    end
    return fu < fv ? (u, fu) : (v, fv)
end

# Find stationary pressures, then solve pressure roots only within monotone
# intervals. A local minimization also searches for narrow spinodal pairs
# that can fall between grid points near a critical temperature.
function _turning_points(c)
    grid = DENSITY_GRID
    slopes = [_slope(eta, c) for eta in grid]
    all(isfinite, slopes) ||
        throw(ConvergenceError("nonfinite pressure derivatives"))
    roots = Float64[]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0
            push!(roots, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(roots, _bisect(eta -> _slope(eta, c), grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if slopes[i - 1] > 0 && slopes[i] > 0 && slopes[i + 1] > 0 &&
           slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            minimum_eta, minimum_slope = _golden_minimum(
                eta -> _slope(eta, c), grid[i - 1], grid[i + 1])
            if minimum_slope < -1.0e-11
                push!(roots, _bisect(eta -> _slope(eta, c),
                                    grid[i - 1], minimum_eta))
                push!(roots, _bisect(eta -> _slope(eta, c),
                                    minimum_eta, grid[i + 1]))
            end
        end
    end
    sort!(roots)
    distinct = Float64[]
    for root in roots
        if 0 < root < ETA_MAX &&
           (isempty(distinct) || root - distinct[end] > 1.0e-11)
            push!(distinct, root)
        end
    end
    return distinct
end

function _pressure_root(c, target, left, right)
    fl = _reduced_pressure(left, c) - target
    fr = _reduced_pressure(right, c) - target
    fl == 0 && return left
    fr == 0 && return right
    fl <= 0 && fr >= 0 ||
        throw(ConvergenceError("pressure root is not bracketed"))

    eta = left < target < right ? target : (left + right) / 2
    best_eta = eta
    best_error = Inf
    for iteration in 1:120
        az = _az_eta(eta, c)
        f = eta * az.Z - target
        isfinite(f) ||
            throw(ConvergenceError("nonfinite pressure during density solve"))
        if abs(f) < best_error
            best_error = abs(f)
            best_eta = eta
        end
        # Absolute allowance scales with floating-point cancellation in eta Z.
        tolerance = 1.0e-12 * abs(target) +
                    32 * eps(Float64) * max(abs(eta), abs(target), 1.0e-300) *
                    max(1.0, abs(az.Z))
        abs(f) <= tolerance && return eta
        if f < 0
            left = eta
        else
            right = eta
        end
        if right - left <= 8 * eps(Float64) * max(abs(eta), 1.0e-300)
            return best_eta
        end
        derivative = _slope(eta, c)
        trial = eta - f / derivative
        if !isfinite(trial) || !(left < trial < right)
            trial = left + (right - left) / 2
        end
        if trial == eta
            trial = left + (right - left) / 2
        end
        eta = trial
    end
    throw(ConvergenceError("density root did not converge"))
end

function _density_roots(c, T, P, turning_points)
    target = P * c.volume / (R * T)
    isfinite(target) && target > 0 ||
        throw(ConvergenceError("pressure cannot be represented at this scale"))
    boundaries = vcat(0.0, turning_points, ETA_MAX)
    roots = Float64[]
    for i in 1:(length(boundaries) - 1)
        left = boundaries[i]
        right = boundaries[i + 1]
        _slope((left + right) / 2, c) > 0 || continue
        fl = _reduced_pressure(left, c) - target
        fr = _reduced_pressure(right, c) - target
        if isfinite(fl) && isfinite(fr) && fl <= 0 && fr >= 0
            eta = _pressure_root(c, target, left, right)
            if eta > 0 && _slope(eta, c) >= -1.0e-9 &&
               (isempty(roots) ||
                abs(eta - roots[end]) > 1.0e-10 * max(eta, 1.0e-12))
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _gibbs_at_root(c, T, P, eta)
    rho = eta / c.volume
    Z = P / (rho * R * T)
    return _az_eta(eta, c).a + Z - 1 - log(Z)
end

function _select_root(c, T, P, phase, turning_points)
    roots = _density_roots(c, T, P, turning_points)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root was found"))
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    values = [_gibbs_at_root(c, T, P, eta) for eta in roots]
    return roots[argmin(values)]
end

function _chemical_properties(p, x, P, eta, c)
    rho = eta / c.volume
    az = _az_eta(eta, c)
    # Enforce the specified pressure identity at the converged root. This is
    # also well behaved for liquid roots where Z is a small difference of
    # much larger repulsive and attractive contributions.
    Z = P / (rho * R * p.T)
    gradient = zeros(length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, COMPLEX_STEP)
        cc = _kernel(p, xc, p.T)
        gradient[i] = imag(_az_eta(rho * cc.volume, cc).a) / COMPLEX_STEP
    end
    weighted_gradient = sum(x .* gradient)
    lnphi = [az.a + Z - 1 + gradient[i] - weighted_gradient - log(Z)
             for i in eachindex(x)]
    all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite chemical potential"))
    return (rho=rho, Z=Z, a=az.a, lnphi=lnphi)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at fixed molar density.
Returns `P_Pa`, full `Z`, `Ares_J_mol`, and `converged`.

Zero density is accepted and returns the ideal-gas limiting values.
At nonzero density the packing fraction must be below one. Negative
pressures and mechanically unstable states can be evaluated by this
fixed-density interface; they are not selected by `evaluate_state`.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    c = _kernel(p, p.x, p.T)
    eta = rho * c.volume
    isfinite(eta) && 0 <= eta < 1 ||
        throw(DomainError(eta, "packing fraction must satisfy 0 <= eta < 1"))
    az = _az_eta(eta, c)
    pressure = rho * R * p.T * az.Z
    helmholtz = R * p.T * az.a
    all(isfinite, (pressure, az.Z, helmholtz)) ||
        throw(ConvergenceError("nonfinite fixed-density result"))
    return (P_Pa=pressure, Z=az.Z, Ares_J_mol=helmholtz,
            converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is `"vapor"`, `"liquid"`, or `"stable"`.
Vapor and liquid select the lowest and highest mechanically stable
density roots. Stable selects the root with the lowest molar Gibbs
energy at the supplied composition; it does not perform a mixture flash.

`Ares` and `Sres` use the ideal gas at the same T, molar density and x.
`Hres` is the residual enthalpy, and `lnphi` contains natural logarithms
of fugacity coefficients. All outputs use SI units.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p = _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_scalar(P_Pa, "P_Pa")
    masses = _masses(molar_mass_g_mol, length(p.x))
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _kernel(p, p.x, p.T)
    turning_points = _turning_points(c)
    eta = _select_root(c, p.T, P, phase, turning_points)
    chemical = _chemical_properties(p, p.x, P, eta, c)

    ct = _kernel(p, p.x, complex(p.T, COMPLEX_STEP))
    aT = imag(_az_eta(chemical.rho * ct.volume, ct).a) / COMPLEX_STEP
    Ares = R * p.T * chemical.a
    Sres = -R * (chemical.a + p.T * aT)
    Hres = R * p.T * (chemical.Z - 1 - p.T * aT)
    all(isfinite, (chemical.rho, chemical.Z, Ares, Sres, Hres)) ||
        throw(ConvergenceError("nonfinite thermodynamic result"))

    return (
        rho_mol_m3=chemical.rho,
        rho_mass_kg_m3=chemical.rho * sum(p.x .* masses) / 1000,
        Z=chemical.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=chemical.lnphi,
        eta=eta,
        converged=true,
    )
end

# Pure saturation also applies to a binary composition at a pure endpoint.
# Coexisting roots are bracketed by spinodals, and their Gibbs energies
# are equated in logarithmic pressure.
function _saturation(p, c, turning_points)
    length(turning_points) >= 2 || return nothing
    scale = R * p.T / c.volume
    maximum_pressure = _reduced_pressure(first(turning_points), c) * scale
    minimum_pressure = _reduced_pressure(last(turning_points), c) * scale
    maximum_pressure > max(0.0, minimum_pressure) || return nothing

    width = maximum_pressure - max(0.0, minimum_pressure)
    upper = maximum_pressure - 1.0e-7 * width
    lower = minimum_pressure > 0 ?
            minimum_pressure + 1.0e-7 * width :
            maximum_pressure * 1.0e-10
    upper > lower > 0 || return nothing

    function difference(P)
        roots = _density_roots(c, p.T, P, turning_points)
        length(roots) >= 2 || return NaN
        return _gibbs_at_root(c, p.T, P, last(roots)) -
               _gibbs_at_root(c, p.T, P, first(roots))
    end

    fl = difference(lower)
    fu = difference(upper)
    isfinite(fl) && isfinite(fu) || return nothing
    if minimum_pressure <= 0
        for iteration in 1:15
            fl >= 0 && break
            lower /= 100
            fl = difference(lower)
            isfinite(fl) || return nothing
        end
    end
    fl >= 0 && fu <= 0 || return nothing
    loglower = log(lower)
    logupper = log(upper)
    P = sqrt(lower * upper)
    residual = Inf
    for iteration in 1:100
        logP = (loglower + logupper) / 2
        P = exp(logP)
        residual = difference(P)
        isfinite(residual) || return nothing
        if abs(residual) < 2.0e-10
            break
        elseif residual > 0
            loglower = logP
        else
            logupper = logP
        end
    end
    abs(residual) < 2.0e-8 || return nothing
    roots = _density_roots(c, p.T, P, turning_points)
    length(roots) >= 2 || return nothing
    liquid = last(roots) / c.volume
    vapor = first(roots) / c.volume
    liquid > 1.0001 * vapor || return nothing
    return (
        P_Pa=P,
        rho_liquid_mol_m3=liquid,
        rho_vapor_mol_m3=vapor,
        residual=abs(residual),
    )
end

function _binary_composition(logodds)
    if logodds >= 0
        t = exp(-logodds)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(logodds)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

function _logsum2(a, b)
    maximum_value = max(a, b)
    return maximum_value + log(exp(a - maximum_value) + exp(b - maximum_value))
end

# Returning nothing here means that a trial left the usable phase domain.
# Programming errors are deliberately not swallowed.
function _bubble_evaluation(p, cl, liquid_turns, logP, logodds)
    isfinite(logP) && isfinite(logodds) && abs(logodds) < 650 ||
        return nothing
    P = exp(logP)
    isfinite(P) && P > 0 || return nothing
    y = _binary_composition(logodds)
    try
        etal = _select_root(cl, p.T, P, "liquid", liquid_turns)
        cv = _kernel(p, y, p.T)
        vapor_turns = _turning_points(cv)
        etav = _select_root(cv, p.T, P, "vapor", vapor_turns)
        rhol = etal / cl.volume
        rhov = etav / cv.volume
        # Exclude the homogeneous solution, which also solves fugacity
        # equality. States effectively at the critical endpoint are refused.
        rhol > 1.0001 * rhov || return nothing
        liquid = _chemical_properties(p, p.x, P, etal, cl)
        vapor = _chemical_properties(p, y, P, etav, cv)
        r1 = log(p.x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1]
        r2 = log(p.x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
        all(isfinite, (r1, r2)) || return nothing
        return (
            P=P, y=y, rhol=rhol, rhov=rhov,
            r1=r1, r2=r2, merit=max(abs(r1), abs(r2)),
        )
    catch error
        if error isa ConvergenceError || error isa DomainError ||
           error isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _bubble_column(p, cl, turns, u, v, base, column)
    h = 2.0e-4
    du = column == 1 ? h : 0.0
    dv = column == 2 ? h : 0.0
    plus = _bubble_evaluation(p, cl, turns, u + du, v + dv)
    minus = _bubble_evaluation(p, cl, turns, u - du, v - dv)
    if plus !== nothing && minus !== nothing
        return ((plus.r1 - minus.r1) / (2 * h),
                (plus.r2 - minus.r2) / (2 * h))
    elseif plus !== nothing
        return ((plus.r1 - base.r1) / h, (plus.r2 - base.r2) / h)
    elseif minus !== nothing
        return ((base.r1 - minus.r1) / h, (base.r2 - minus.r2) / h)
    end
    return nothing
end

function _bubble_newton(p, cl, turns, initial_logP, initial_logodds)
    u = initial_logP
    v = initial_logodds
    base = _bubble_evaluation(p, cl, turns, u, v)
    base === nothing && return nothing
    for iteration in 1:65
        if base.merit < 5.0e-9
            return (
                P_Pa=base.P,
                y_vapor=base.y ./ sum(base.y),
                rho_liquid_mol_m3=base.rhol,
                rho_vapor_mol_m3=base.rhov,
                converged=true,
                fugacity_log_residual=base.merit,
            )
        end

        column1 = _bubble_column(p, cl, turns, u, v, base, 1)
        column2 = _bubble_column(p, cl, turns, u, v, base, 2)
        ssdu = _logsum2(log(base.y[1]) + base.r1,
                       log(base.y[2]) + base.r2)
        ssdv = base.r1 - base.r2
        du = ssdu
        dv = ssdv
        if column1 !== nothing && column2 !== nothing
            j11, j21 = column1
            j12, j22 = column2
            determinant = j11 * j22 - j12 * j21
            jscale = max(abs(j11), abs(j12), abs(j21), abs(j22), 1.0e-20)
            if abs(determinant) > 1.0e-12 * jscale^2
                du = (-base.r1 * j22 + j12 * base.r2) / determinant
                dv = (j21 * base.r1 - j11 * base.r2) / determinant
            end
        end

        accepted = false
        for (trialdu, trialdv) in ((du, dv), (ssdu, ssdv))
            all(isfinite, (trialdu, trialdv)) || continue
            step_scale = max(1.0, abs(trialdu) / 2, abs(trialdv) / 4)
            trialdu /= step_scale
            trialdv /= step_scale
            fraction = 1.0
            for line_iteration in 1:17
                newu = u + fraction * trialdu
                newv = v + fraction * trialdv
                trial = _bubble_evaluation(p, cl, turns, newu, newv)
                if trial !== nothing &&
                   (trial.merit < base.merit * (1 - 1.0e-4 * fraction) ||
                    trial.merit < 5.0e-9)
                    u = newu
                    v = newv
                    base = trial
                    accepted = true
                    break
                end
                fraction /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message,
    )
end

function _optional_saturation(p, c, turns)
    try
        return _saturation(p, c, turns)
    catch error
        if error isa ConvergenceError || error isa DomainError ||
           error isa OverflowError
            return nothing
        end
        rethrow()
    end
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary vapor-liquid bubble point from equality of both
component fugacities. Returns pressure, normalized vapor composition,
liquid/vapor molar densities, and `converged`.

Pure composition endpoints are supported through a saturation calculation.
A failed search returns `converged=false` and NaN numerical fields.
Near-critical indistinguishable phases are not reported as bubble points.
This is a vapor-liquid solver, not a liquid-liquid stability calculation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p = _parameters(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameters"))
    _masses(molar_mass_g_mol, 2)
    cl = _kernel(p, p.x, p.T)
    liquid_turns = _turning_points(cl)

    if count(z -> z > 0, p.x) == 1
        saturation = _optional_saturation(p, cl, liquid_turns)
        saturation === nothing &&
            return _bubble_failure("no distinct pure-endpoint coexistence found")
        return (
            P_Pa=saturation.P_Pa,
            y_vapor=copy(p.x),
            rho_liquid_mol_m3=saturation.rho_liquid_mol_m3,
            rho_vapor_mol_m3=saturation.rho_vapor_mol_m3,
            converged=true,
            fugacity_log_residual=saturation.residual,
        )
    end

    # Saturation pressures supply starting values only. A supercritical
    # component instead receives a dimensional EOS pressure scale. Every
    # accepted result is subsequently solved using the mixture EOS.
    volatility = zeros(2)
    for i in 1:2
        xpure = zeros(2)
        xpure[i] = 1
        cpure = _kernel(p, xpure, p.T)
        pure_turns = _turning_points(cpure)
        saturation = _optional_saturation(p, cpure, pure_turns)
        volatility[i] = saturation === nothing ?
                        R * p.T / (20 * cpure.volume) :
                        saturation.P_Pa
    end
    weights = p.x .* volatility
    initial_pressure = sum(weights)
    initial_logodds = log(weights[1]) - log(weights[2])
    first_result = _bubble_newton(p, cl, liquid_turns,
                                 log(initial_pressure), initial_logodds)
    first_result !== nothing && return first_result

    scale = R * p.T / cl.volume
    liquid_floor = 0.0
    if !isempty(liquid_turns)
        liquid_floor = max(0.0,
            _reduced_pressure(last(liquid_turns), cl) * scale)
    end
    pressure_floor = max(scale * 1.0e-12,
                         liquid_floor * (1 + 1.0e-6) + scale * 1.0e-10)
    seeds = [
        initial_pressure,
        max(scale * 1.0e-6, pressure_floor),
        initial_pressure / 4,
        2 * initial_pressure,
        scale * 1.0e-8,
        scale * 1.0e-4,
        scale * 1.0e-3,
        scale * 0.005,
        scale * 0.02,
        scale * 0.05,
        scale * 0.1,
        scale * 0.2,
        scale * 0.5,
        scale,
    ]

    for (index, seed) in enumerate(seeds)
        Pseed = max(seed, pressure_floor)
        local liquid
        try
            eta = _select_root(cl, p.T, Pseed, "liquid", liquid_turns)
            liquid = _chemical_properties(p, p.x, Pseed, eta, cl)
        catch error
            if error isa ConvergenceError || error isa DomainError ||
               error isa OverflowError
                continue
            end
            rethrow()
        end
        logweight1 = log(p.x[1]) + liquid.lnphi[1]
        logweight2 = log(p.x[2]) + liquid.lnphi[2]
        ideal_logodds = logweight1 - logweight2
        ideal_logP = log(Pseed) + _logsum2(logweight1, logweight2)
        ideal_logP = clamp(ideal_logP, log(scale) - 50, log(scale) + 10)
        for seed_logP in (ideal_logP, log(Pseed))
            result = _bubble_newton(p, cl, liquid_turns,
                                    seed_logP, ideal_logodds)
            result !== nothing && return result
        end
        if index <= 4
            result = _bubble_newton(p, cl, liquid_turns, log(Pseed),
                                    log(p.x[1]) - log(p.x[2]))
            result !== nothing && return result
        end
    end
    return _bubble_failure(
        "bubble search did not find distinct phases satisfying both fugacities")
end

end