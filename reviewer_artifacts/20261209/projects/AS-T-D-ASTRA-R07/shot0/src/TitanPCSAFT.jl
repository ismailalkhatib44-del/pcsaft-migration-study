module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_MAX = ETA_LIMIT * (1.0 - 1.0e-10)

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, err::ConvergenceError) =
    print(io, "PC-SAFT calculation failed: ", err.message)

# A first-order directional dual number. No external differentiation package
# is needed. Internal composition derivatives do not normalize their inputs.
struct Dual <: Number
    value::Float64
    derivative::Float64
end

Base.zero(::Type{Dual}) = Dual(0.0, 0.0)
Base.zero(::Dual) = Dual(0.0, 0.0)
Base.one(::Type{Dual}) = Dual(1.0, 0.0)
Base.one(::Dual) = Dual(1.0, 0.0)
Base.isfinite(a::Dual) = isfinite(a.value) && isfinite(a.derivative)

Base.:+(a::Dual, b::Dual) =
    Dual(a.value + b.value, a.derivative + b.derivative)
Base.:+(a::Dual, b::Real) = Dual(a.value + b, a.derivative)
Base.:+(a::Real, b::Dual) = b + a
Base.:-(a::Dual) = Dual(-a.value, -a.derivative)
Base.:-(a::Dual, b::Dual) =
    Dual(a.value - b.value, a.derivative - b.derivative)
Base.:-(a::Dual, b::Real) = Dual(a.value - b, a.derivative)
Base.:-(a::Real, b::Dual) = Dual(a - b.value, -b.derivative)
Base.:*(a::Dual, b::Dual) =
    Dual(a.value * b.value, a.derivative * b.value + a.value * b.derivative)
Base.:*(a::Dual, b::Real) = Dual(a.value * b, a.derivative * b)
Base.:*(a::Real, b::Dual) = b * a
Base.:/(a::Dual, b::Dual) =
    Dual(a.value / b.value,
         (a.derivative - (a.value / b.value) * b.derivative) / b.value)
Base.:/(a::Dual, b::Real) = Dual(a.value / b, a.derivative / b)
Base.:/(a::Real, b::Dual) =
    Dual(a / b.value, -(a / b.value) * b.derivative / b.value)
Base.inv(a::Dual) = 1.0 / a

function Base.:^(a::Dual, n::Integer)
    n == 0 && return Dual(1.0, 0.0)
    return Dual(a.value^n, n * a.value^(n - 1) * a.derivative)
end

function Base.exp(a::Dual)
    e = exp(a.value)
    return Dual(e, e * a.derivative)
end

Base.log(a::Dual) = Dual(log(a.value), a.derivative / a.value)
Base.log1p(a::Dual) = Dual(log1p(a.value), a.derivative / (1.0 + a.value))

_value(a::Real) = Float64(a)
_value(a::Dual) = a.value

# Gross and Sadowski (2001), Table 1. Tuple index j corresponds to power j-1.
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
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    epsilon_pair::Matrix{Float64}
end

function _positive_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _real_vector(values, name)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(values)
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _positive_vector(values, name, n)
    result = _real_vector(values, name)
    length(result) == n ||
        throw(DimensionMismatch("$name must have $n elements"))
    all(v -> v > 0.0, result) ||
        throw(ArgumentError("$name must contain positive numbers"))
    return result
end

function _prepare(x, m, sigma_A, epsilon_K, kij)
    composition = _real_vector(x, "x")
    n = length(composition)
    1 <= n <= 2 ||
        throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0.0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total

    segments = _positive_vector(m, "m", n)
    diameters = _positive_vector(sigma_A, "sigma_A", n)
    energies = _positive_vector(epsilon_K, "epsilon_K", n)

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    interaction = Float64.(kij)
    all(isfinite, interaction) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(interaction[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        interaction[i, i] = 0.0
        for j in (i + 1):n
            tolerance = 1.0e-12 * max(1.0, abs(interaction[i, j]),
                                      abs(interaction[j, i]))
            abs(interaction[i, j] - interaction[j, i]) <= tolerance ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * interaction[i, j] + 0.5 * interaction[j, i]
            interaction[i, j] = k
            interaction[j, i] = k
        end
    end

    sigma3 = zeros(n, n)
    epsilon_pair = zeros(n, n)
    for i in 1:n, j in 1:n
        sigma3[i, j] = (0.5 * diameters[i] + 0.5 * diameters[j])^3
        epsilon_pair[i, j] =
            sqrt(energies[i]) * sqrt(energies[j]) * (1.0 - interaction[i, j])
    end
    all(isfinite, sigma3) && all(isfinite, epsilon_pair) ||
        throw(ArgumentError("mixed parameters exceed the numerical range"))
    model = Model(segments, diameters, energies, interaction, sigma3, epsilon_pair)
    return composition, model
end

# Isothermal quantities are computed once for each composition. The same
# structure also accepts dual numbers for temperature/composition derivatives.
struct Isotherm{S}
    T::S
    x::Vector{S}
    d::Vector{S}
    m::Vector{Float64}
    mbar::S
    moment3::S
    zeta2_per_eta::S
    hs_ratio1::S
    hs_ratio2::S
    number_per_eta::S
    pressure_scale::S
    mix1::S
    mix2::S
    a::NTuple{7,S}
    b::NTuple{7,S}
end

function _isotherm(T, x, model::Model)
    seed = T + x[1]
    temp = zero(seed) + T
    xs = [zero(seed) + xi for xi in x]
    n = length(xs)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / temp)) for i in 1:n]
    s0 = zero(seed)
    s1 = zero(seed)
    s2 = zero(seed)
    s3 = zero(seed)
    for i in 1:n
        w = xs[i] * model.m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    isfinite(_value(s3)) && _value(s3) > 0.0 ||
        throw(ConvergenceError("segment moments are not representable"))
    u = (s0 - 1.0) / s0
    v = (s0 - 1.0) * (s0 - 2.0) / s0^2
    a = ntuple(j -> A0[j] + u * A1[j] + v * A2[j], 7)
    b = ntuple(j -> B0[j] + u * B1[j] + v * B2[j], 7)

    mix1 = zero(seed)
    mix2 = zero(seed)
    for i in 1:n, j in 1:n
        w = xs[i] * xs[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        e = model.epsilon_pair[i, j] / temp
        mix1 += w * e
        mix2 += w * e^2
    end
    number_per_eta = 6.0 / (pi * s3)
    pressure_scale = R * temp * number_per_eta / NUMBER_DENSITY_FACTOR
    isfinite(_value(pressure_scale)) && _value(pressure_scale) > 0.0 ||
        throw(ConvergenceError("pressure scale is not representable"))
    return Isotherm(temp, xs, d, model.m, s0, s3, s2 / s3,
                    s1 * s2 / (s0 * s3), s2^3 / (s0 * s3^2),
                    number_per_eta, pressure_scale, mix1, mix2, a, b)
end

# Return I(eta) and d[eta*I(eta)]/deta by Horner evaluation.
function _polynomial_pair(coefficients, eta)
    p = coefficients[7]
    q = 7.0 * coefficients[7]
    for j in 6:-1:1
        p = p * eta + coefficients[j]
        q = q * eta + j * coefficients[j]
    end
    return p, q
end

# Reduced Helmholtz energy and residual compressibility.
# Moment ratios remove the removable density singularities of Appendix A.6.
function _terms(iso::Isotherm, eta)
    q = 1.0 - eta
    zeta2 = eta * iso.zeta2_per_eta

    ahs = 3.0 * iso.hs_ratio1 * eta / q +
          iso.hs_ratio2 * eta / q^2 +
          (iso.hs_ratio2 - 1.0) * log1p(-eta)
    zhs = eta / q +
          3.0 * iso.hs_ratio1 * eta / q^2 +
          iso.hs_ratio2 * eta^2 * (3.0 - eta) / q^3
    ahc = iso.mbar * ahs
    zhc = iso.mbar * zhs

    for i in eachindex(iso.x)
        d = iso.d[i]
        gminus1 = eta / q + 1.5 * d * zeta2 / q^2 +
                  0.5 * d^2 * zeta2^2 / q^3
        rho_dg = eta / q^2 +
                 (d / 2.0) * (3.0 * zeta2 / q^2 +
                              6.0 * zeta2 * eta / q^3) +
                 (d / 2.0)^2 * (4.0 * zeta2^2 / q^3 +
                                 6.0 * zeta2^2 * eta / q^4)
        weight = iso.x[i] * (iso.m[i] - 1.0)
        ahc -= weight * log1p(gminus1)
        zhc -= weight * rho_dg / (1.0 + gminus1)
    end

    f1 = (8.0 * eta - 2.0 * eta^2) / q^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (q^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + iso.mbar * f1 + (1.0 - iso.mbar) * f2)
    c2 = -c1^2 *
         (iso.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
          (1.0 - iso.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (q^3 * (2.0 - eta)^3))
    i1, j1 = _polynomial_pair(iso.a, eta)
    i2, j2 = _polynomial_pair(iso.b, eta)
    number_density = eta * iso.number_per_eta
    adisp = -2.0 * pi * number_density * i1 * iso.mix1 -
            pi * number_density * iso.mbar * c1 * i2 * iso.mix2
    zdisp = -2.0 * pi * number_density * j1 * iso.mix1 -
            pi * number_density * iso.mbar *
            (c1 * j2 + c2 * eta * i2) * iso.mix2
    zr = zhc + zdisp
    return (a=ahc + adisp, zr=zr, Z=1.0 + zr)
end

_shape(iso, eta) = eta * _terms(iso, eta).Z

function _shape_slope(iso, eta::Float64)
    result = _shape(iso, Dual(eta, 1.0))
    isfinite(result) ||
        throw(ConvergenceError("nonfinite pressure or pressure derivative"))
    return result.value, result.derivative
end

_opposite(a, b) = (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0)

function _bisect_zero(f, a, b, fa, fb; xtol=2.0e-14)
    fa == 0.0 && return a
    fb == 0.0 && return b
    _opposite(fa, fb) ||
        throw(ConvergenceError("a root was not bracketed"))
    for iteration in 1:100
        c = a + 0.5 * (b - a)
        fc = f(c)
        isfinite(fc) || throw(ConvergenceError("nonfinite root residual"))
        if fc == 0.0 || b - a <= xtol * max(1.0, abs(c))
            return c
        end
        if _opposite(fa, fc)
            b, fb = c, fc
        else
            a, fa = c, fc
        end
    end
    return a + 0.5 * (b - a)
end

# Refine a local minimum (direction=1) or maximum (direction=-1) of dP/deta.
# This also catches narrow spinodal pairs between samples near criticality.
function _slope_extremum(iso, left, right, direction)
    golden = (sqrt(5.0) - 1.0) / 2.0
    a, b = left, right
    c = b - golden * (b - a)
    d = a + golden * (b - a)
    fc = direction * _shape_slope(iso, c)[2]
    fd = direction * _shape_slope(iso, d)[2]
    for iteration in 1:65
        b - a < 5.0e-14 && break
        if fc < fd
            b = d
            d, fd = c, fc
            c = b - golden * (b - a)
            fc = direction * _shape_slope(iso, c)[2]
        else
            a = c
            c, fc = d, fd
            d = a + golden * (b - a)
            fd = direction * _shape_slope(iso, d)[2]
        end
    end
    e = a + 0.5 * (b - a)
    return e, _shape_slope(iso, e)[2]
end

struct Branch
    lo::Float64
    hi::Float64
    pressure_lo::Float64
    pressure_hi::Float64
end

function _branches(iso::Isotherm{Float64})
    grid = sort!(unique!(vcat(
        [0.0],
        exp.(collect(range(log(1.0e-13), log(1.0e-2); length=96))),
        collect(range(0.001, ETA_MAX; length=512)))))
    slopes = [_shape_slope(iso, eta)[2] for eta in grid]
    extrema = Float64[]
    slope_function = eta -> _shape_slope(iso, eta)[2]

    for i in 1:(length(grid) - 1)
        slopes[i] == 0.0 && push!(extrema, grid[i])
        if _opposite(slopes[i], slopes[i + 1])
            push!(extrema, _bisect_zero(slope_function, grid[i], grid[i + 1],
                                        slopes[i], slopes[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        sa, sb, sc = slopes[i - 1], slopes[i], slopes[i + 1]
        direction = 0.0
        if sa > 0.0 && sb > 0.0 && sc > 0.0 && sb < min(sa, sc)
            direction = 1.0
        elseif sa < 0.0 && sb < 0.0 && sc < 0.0 && sb > max(sa, sc)
            direction = -1.0
        end
        if direction != 0.0
            e, se = _slope_extremum(iso, grid[i - 1], grid[i + 1], direction)
            if _opposite(sa, se)
                push!(extrema, _bisect_zero(slope_function, grid[i - 1], e, sa, se))
            end
            if _opposite(se, sc)
                push!(extrema, _bisect_zero(slope_function, e, grid[i + 1], se, sc))
            end
        end
    end

    rawcuts = sort!(vcat([0.0], extrema, [ETA_MAX]))
    cuts = Float64[]
    for eta in rawcuts
        if isempty(cuts) || eta - cuts[end] > 2.0e-12
            push!(cuts, eta)
        end
    end
    cuts[end] < ETA_MAX && push!(cuts, ETA_MAX)
    branches = Branch[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        if _shape_slope(iso, (lo + hi) / 2.0)[2] > 0.0
            plo = _shape(iso, lo)
            phi = _shape(iso, hi)
            isfinite(plo) && isfinite(phi) ||
                throw(ConvergenceError("nonfinite branch endpoint pressure"))
            phi > plo && push!(branches, Branch(lo, hi, plo, phi))
        end
    end
    isempty(branches) &&
        throw(ConvergenceError("no mechanically stable density interval found"))
    return branches
end

function _root_in_branch(iso, branch::Branch, target::Float64)
    branch.pressure_lo <= target <= branch.pressure_hi || return nothing
    a, b = branch.lo, branch.hi
    fraction = (target - branch.pressure_lo) /
               (branch.pressure_hi - branch.pressure_lo)
    eta = a + fraction * (b - a)
    if !(a < eta < b)
        eta = a + 0.5 * (b - a)
    end
    for iteration in 1:120
        value, slope = _shape_slope(iso, eta)
        residual = value - target
        tolerance = 5.0e-13 * abs(target) +
                    32.0 * eps(Float64) * max(abs(eta), abs(target))
        abs(residual) <= tolerance && break
        if residual < 0.0
            a = eta
        else
            b = eta
        end
        if b - a <= 16.0 * eps(max(abs(a), abs(b)))
            eta = a + 0.5 * (b - a)
            break
        end
        candidate = slope > 0.0 ? eta - residual / slope : NaN
        width = b - a
        if !isfinite(candidate) || !(a < candidate < b) ||
           min(candidate - a, b - candidate) < 0.02 * width
            candidate = a + 0.5 * width
        end
        eta = candidate
    end

    value, slope = _shape_slope(iso, eta)
    if abs(value - target) > 2.0e-8 * max(abs(target), floatmin(Float64))
        throw(ConvergenceError("density iteration did not close the pressure residual"))
    end
    if eta <= 0.0 || slope <= 0.0 || _terms(iso, eta).Z <= 0.0
        return nothing
    end
    return eta
end

function _all_roots(iso, branches, P)
    target = P / iso.pressure_scale
    roots = Float64[]
    for branch in branches
        root = _root_in_branch(iso, branch, target)
        root === nothing || push!(roots, root)
    end
    sort!(roots)
    distinct = Float64[]
    for root in roots
        if isempty(distinct) ||
           abs(root - distinct[end]) >
           1.0e-10 * max(abs(root), abs(distinct[end]), 1.0e-8)
            push!(distinct, root)
        end
    end
    return distinct
end

function _gibbs_reduced(iso, eta)
    result = _terms(iso, eta)
    result.Z > 0.0 || throw(ConvergenceError("nonpositive compressibility factor"))
    return result.a + result.zr - log1p(result.zr)
end

function _eta_for(iso, branches, P, phase::Symbol)
    roots = _all_roots(iso, branches, P)
    isempty(roots) &&
        throw(ConvergenceError("no positive, mechanically stable root at the requested pressure"))
    phase === :vapor && return first(roots)
    phase === :liquid && return last(roots)
    values = [_gibbs_reduced(iso, eta) for eta in roots]
    return roots[argmin(values)]
end

function _fugacity(iso::Isotherm{Float64}, eta::Float64, model::Model)
    base = _terms(iso, eta)
    isfinite(base.a) && isfinite(base.Z) && base.Z > 0.0 ||
        throw(ConvergenceError("invalid state for fugacity evaluation"))
    number_density = eta * iso.number_per_eta
    gradient = zeros(length(iso.x))
    for k in eachindex(iso.x)
        xd = [Dual(iso.x[i], i == k ? 1.0 : 0.0) for i in eachindex(iso.x)]
        differentiated = _isotherm(iso.T, xd, model)
        # Keep number density fixed: eta changes with the composition moments.
        eta_d = number_density / differentiated.number_per_eta
        gradient[k] = _terms(differentiated, eta_d).a.derivative
    end
    weighted = sum(iso.x .* gradient)
    lnz = log1p(base.zr)
    lnphi = [base.a + base.zr + gradient[i] - weighted - lnz
             for i in eachindex(iso.x)]
    all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite fugacity coefficient"))
    return (lnphi=lnphi, a=base.a, zr=base.zr, Z=base.Z, eta=eta,
            rho_mol_m3=number_density / NUMBER_DENSITY_FACTOR)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT pressure and residual molar Helmholtz energy
at fixed molar density. Zero density gives the exact ideal-gas limit.
A fixed-density evaluation does not imply phase or mechanical stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    composition, model = _prepare(x, m, sigma_A, epsilon_K, kij)
    iso = _isotherm(T, composition, model)
    eta = rho * NUMBER_DENSITY_FACTOR / iso.number_per_eta
    0.0 <= eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction must be below pi/(3*sqrt(2))"))
    result = _terms(iso, eta)
    P = R * T * rho * result.Z
    A = R * T * result.a
    all(isfinite, (P, result.Z, A)) ||
        throw(ConvergenceError("nonfinite fixed-density result"))
    return (P_Pa=P, Z=result.Z, Ares_J_mol=A, eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. phase is "stable", "vapor", or "liquid".
Sres_J_mol_K uses the same-T, same-density ideal-gas reference appearing
in the supplied public table. Sres_PT_J_mol_K additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_scalar(T_K, "T_K")
    P = _positive_scalar(P_Pa, "P_Pa")
    composition, model = _prepare(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, "molar_mass_g_mol",
                              length(composition))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase_name = lowercase(strip(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    iso = _isotherm(T, composition, model)
    branches = _branches(iso)
    eta = _eta_for(iso, branches, P, Symbol(phase_name))
    result = _fugacity(iso, eta, model)

    number_density = eta * iso.number_per_eta
    differentiated = _isotherm(Dual(T, 1.0), composition, model)
    eta_d = number_density / differentiated.number_per_eta
    a_T = _terms(differentiated, eta_d).a.derivative
    A = R * T * result.a
    H = R * T * (-T * a_T + result.zr)
    S = R * (-result.a - T * a_T)
    lnz = log1p(result.zr)
    S_PT = S + R * lnz
    G = R * T * (result.a + result.zr - lnz)
    mass_density = result.rho_mol_m3 * sum(composition .* masses) * 1.0e-3
    P_calculated = R * T * result.rho_mol_m3 * result.Z
    all(isfinite, (A, H, S, S_PT, G, mass_density, P_calculated)) ||
        throw(ConvergenceError("nonfinite state property"))
    abs(P_calculated - P) <= 3.0e-8 * P ||
        throw(ConvergenceError("final state pressure does not match the input"))
    return (rho_mol_m3=result.rho_mol_m3,
            rho_mass_kg_m3=mass_density,
            Z=result.Z,
            Ares_J_mol=A,
            Hres_J_mol=H,
            Sres_J_mol_K=S,
            Sres_PT_J_mol_K=S_PT,
            Gres_J_mol=G,
            lnphi=result.lnphi,
            mu_res_over_RT=result.lnphi .+ lnz,
            P_Pa=P_calculated,
            eta=eta,
            converged=true)
end

# Pure saturation also supplies binary starting estimates. It is calculated
# from the EOS, not from empirical vapor-pressure correlations or lookup data.
function _pure_at(iso, vapor_branch, liquid_branch, log_target)
    target = exp(log_target)
    eta_v = _root_in_branch(iso, vapor_branch, target)
    eta_l = _root_in_branch(iso, liquid_branch, target)
    (eta_v === nothing || eta_l === nothing) && return nothing
    eta_l > eta_v * (1.0 + 2.0e-6) || return nothing
    residual = _gibbs_reduced(iso, eta_l) - _gibbs_reduced(iso, eta_v)
    isfinite(residual) || return nothing
    return (P=iso.pressure_scale * target, eta_l=eta_l,
            eta_v=eta_v, residual=residual)
end

function _try_pure_at(args...)
    try
        return _pure_at(args...)
    catch err
        err isa ConvergenceError || rethrow()
        return nothing
    end
end

function _pure_saturation(iso)
    branches = _branches(iso)
    length(branches) >= 2 || return nothing
    vapor_branch = first(branches)
    liquid_branch = last(branches)
    lo = max(0.0, vapor_branch.pressure_lo, liquid_branch.pressure_lo)
    hi = min(vapor_branch.pressure_hi, liquid_branch.pressure_hi)
    hi > lo && hi > 0.0 || return nothing
    span = hi - lo
    lower = lo > 0.0 ? lo + 1.0e-8 * span : hi * 1.0e-13
    upper = hi - 1.0e-8 * span
    0.0 < lower < upper || return nothing

    previous_log = nothing
    previous_result = nothing
    for log_target in range(log(lower), log(upper); length=90)
        current = _try_pure_at(iso, vapor_branch, liquid_branch, log_target)
        current === nothing && continue
        abs(current.residual) < 5.0e-10 && return current
        if previous_result !== nothing &&
           _opposite(previous_result.residual, current.residual)
            a, b = previous_log, log_target
            fa = previous_result.residual
            for iteration in 1:85
                c = a + 0.5 * (b - a)
                middle = _try_pure_at(iso, vapor_branch, liquid_branch, c)
                middle === nothing && return nothing
                abs(middle.residual) < 5.0e-10 && return middle
                if _opposite(fa, middle.residual)
                    b = c
                else
                    a, fa = c, middle.residual
                end
                if b - a < 1.0e-12
                    return abs(middle.residual) < 1.0e-8 ? middle : nothing
                end
            end
            return nothing
        end
        previous_log, previous_result = log_target, current
    end
    return nothing
end

function _try_saturation(iso)
    try
        return _pure_saturation(iso)
    catch err
        err isa ConvergenceError || rethrow()
        return nothing
    end
end

function _binary_composition(q)
    if q >= 0.0
        e = exp(-q)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(q)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_eval(u, q, liquid_iso, liquid_branches, model; vapor_cache=nothing)
    isfinite(u) && isfinite(q) && -740.0 < u < 700.0 && abs(q) < 700.0 ||
        return nothing
    P = exp(u)
    y = _binary_composition(q)
    if vapor_cache !== nothing && vapor_cache.q == q
        vapor_iso = vapor_cache.iso
        vapor_branches = vapor_cache.branches
    else
        vapor_iso = _isotherm(liquid_iso.T, y, model)
        vapor_branches = _branches(vapor_iso)
    end
    eta_l = _eta_for(liquid_iso, liquid_branches, P, :liquid)
    eta_v = _eta_for(vapor_iso, vapor_branches, P, :vapor)
    # Packing fraction distinguishes phases even for large differences in
    # molecular size, for which liquid molar density need not exceed vapor's.
    eta_l > eta_v * (1.0 + 2.0e-6) || return nothing
    liquid = _fugacity(liquid_iso, eta_l, model)
    vapor = _fugacity(vapor_iso, eta_v, model)
    residual = (
        log(liquid_iso.x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(liquid_iso.x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    )
    all(isfinite, residual) || return nothing
    return (u=u, q=q, P=P, y=y, liquid=liquid, vapor=vapor,
            residual=residual, score=max(abs(residual[1]), abs(residual[2])),
            cache=(q=q, iso=vapor_iso, branches=vapor_branches))
end

function _try_bubble_eval(args...; kwargs...)
    try
        return _bubble_eval(args...; kwargs...)
    catch err
        err isa ConvergenceError || rethrow()
        return nothing
    end
end

function _acceptable_bubble(result, liquid_iso, liquid_branches)
    result === nothing && return false
    result.score < 1.0e-8 || return false
    if maximum(abs.(result.y .- liquid_iso.x)) < 1.0e-6
        # An azeotrope can have x=y, but then it must still have separate
        # homogeneous density roots. Reject collapse onto a single branch.
        length(_all_roots(liquid_iso, liquid_branches, result.P)) >= 2 ||
            return false
    end
    return true
end

function _difference_column(plus, minus, center, h)
    if plus !== nothing && minus !== nothing
        return ((plus.residual[1] - minus.residual[1]) / (2.0 * h),
                (plus.residual[2] - minus.residual[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.residual[1] - center.residual[1]) / h,
                (plus.residual[2] - center.residual[2]) / h)
    elseif minus !== nothing
        return ((center.residual[1] - minus.residual[1]) / h,
                (center.residual[2] - minus.residual[2]) / h)
    end
    return nothing
end

function _bubble_newton(u, q, liquid_iso, liquid_branches, model)
    for iteration in 1:70
        center = _try_bubble_eval(u, q, liquid_iso, liquid_branches, model)
        center === nothing && return nothing
        if center.score < 5.0e-9
            return _acceptable_bubble(center, liquid_iso, liquid_branches) ?
                   center : nothing
        end
        h = 1.0e-4
        pu = _try_bubble_eval(u + h, q, liquid_iso, liquid_branches, model;
                              vapor_cache=center.cache)
        mu = _try_bubble_eval(u - h, q, liquid_iso, liquid_branches, model;
                              vapor_cache=center.cache)
        pq = _try_bubble_eval(u, q + h, liquid_iso, liquid_branches, model)
        mq = _try_bubble_eval(u, q - h, liquid_iso, liquid_branches, model)
        colu = _difference_column(pu, mu, center, h)
        colq = _difference_column(pq, mq, center, h)
        (colu === nothing || colq === nothing) && return nothing

        a, c = colu
        b, d = colq
        f1, f2 = center.residual
        determinant = a * d - b * c
        scale = max(abs(a), abs(b), abs(c), abs(d), 1.0e-12)
        if abs(determinant) > 1.0e-10 * scale^2
            du = (-d * f1 + b * f2) / determinant
            dq = (c * f1 - a * f2) / determinant
        else
            # A regularized least-squares step for a poorly conditioned Jacobian.
            lambda = 1.0e-6 * (a^2 + b^2 + c^2 + d^2 + 1.0)
            aa = a^2 + c^2 + lambda
            bb = a * b + c * d
            dd = b^2 + d^2 + lambda
            g1 = a * f1 + c * f2
            g2 = b * f1 + d * f2
            detnormal = aa * dd - bb^2
            du = (-dd * g1 + bb * g2) / detnormal
            dq = (bb * g1 - aa * g2) / detnormal
        end
        isfinite(du) && isfinite(dq) || return nothing
        reduction = max(1.0, abs(du) / 1.5, abs(dq) / 4.0)
        du /= reduction
        dq /= reduction

        accepted = false
        step = 1.0
        for backtrack in 1:22
            trial = _try_bubble_eval(u + step * du, q + step * dq,
                                     liquid_iso, liquid_branches, model;
                                     vapor_cache=center.cache)
            if trial !== nothing &&
               (trial.score < (1.0 - 1.0e-4 * step) * center.score ||
                trial.score < 5.0e-9)
                u, q = trial.u, trial.q
                accepted = true
                break
            end
            step *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_result(result, liquid_iso, liquid_branches, model)
    final = _try_bubble_eval(result.u, result.q, liquid_iso, liquid_branches, model)
    _acceptable_bubble(final, liquid_iso, liquid_branches) ||
        throw(ConvergenceError("bubble point failed its final fugacity check"))
    return (P_Pa=final.P,
            y_vapor=copy(final.y),
            rho_liquid_mol_m3=final.liquid.rho_mol_m3,
            rho_vapor_mol_m3=final.vapor.rho_mol_m3,
            converged=true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. Pure-composition endpoints reduce to pure-fluid saturation.
Throws ConvergenceError if distinct coexisting phases cannot be resolved.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "T_K")
    x, model = _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter sets"))
    _positive_vector(molar_mass_g_mol, "molar_mass_g_mol", 2)
    liquid_iso = _isotherm(T, x, model)

    if x[1] == 0.0 || x[2] == 0.0
        saturation = _try_saturation(liquid_iso)
        saturation === nothing &&
            throw(ConvergenceError("no resolved pure-fluid saturation at this temperature"))
        return (P_Pa=saturation.P,
                y_vapor=copy(x),
                rho_liquid_mol_m3=saturation.eta_l * liquid_iso.number_per_eta /
                                  NUMBER_DENSITY_FACTOR,
                rho_vapor_mol_m3=saturation.eta_v * liquid_iso.number_per_eta /
                                 NUMBER_DENSITY_FACTOR,
                converged=true)
    end

    liquid_branches = _branches(liquid_iso)
    estimates = zeros(2)
    for i in 1:2
        pure_x = [i == j ? 1.0 : 0.0 for j in 1:2]
        pure_iso = _isotherm(T, pure_x, model)
        saturation = _try_saturation(pure_iso)
        estimates[i] = saturation === nothing ?
                       0.03 * pure_iso.pressure_scale : saturation.P
    end
    initial_pressure = sum(x .* estimates)
    qx = log(x[1]) - log(x[2])
    initial_q = qx + log(estimates[1]) - log(estimates[2])

    for q in (initial_q, qx)
        result = _bubble_newton(log(initial_pressure), clamp(q, -690.0, 690.0),
                                liquid_iso, liquid_branches, model)
        result === nothing ||
            return _bubble_result(result, liquid_iso, liquid_branches, model)
    end

    # Broader deterministic starts when a component is supercritical or the
    # pure-fluid estimates place the initial state outside a phase branch.
    max_liquid_pressure = last(liquid_branches).pressure_hi * liquid_iso.pressure_scale
    upper = min(0.999 * max_liquid_pressure,
                max(liquid_iso.pressure_scale, maximum(estimates) * 20.0))
    lower = min(minimum(estimates) * 1.0e-3, liquid_iso.pressure_scale * 1.0e-10)
    lower = max(lower, floatmin(Float64))
    isfinite(upper) && 0.0 < lower < upper ||
        throw(ConvergenceError("could not establish a bubble-point pressure search interval"))

    logs = collect(range(log(lower), log(upper); length=64))
    if lower < initial_pressure < upper
        push!(logs, log(initial_pressure))
    end
    sort!(logs)
    seed_qs = unique(clamp.([qx, qx - 4.0, qx + 4.0, initial_q,
                             qx - 8.0, qx + 8.0], -690.0, 690.0))
    caches = Any[]
    for q in seed_qs
        try
            vapor_iso = _isotherm(T, _binary_composition(q), model)
            push!(caches, (q=q, iso=vapor_iso, branches=_branches(vapor_iso)))
        catch err
            err isa ConvergenceError || rethrow()
        end
    end

    candidates = Any[]
    for u in logs
        for cache in caches
            candidate = _try_bubble_eval(u, cache.q, liquid_iso, liquid_branches, model;
                                         vapor_cache=cache)
            if candidate !== nothing
                if _acceptable_bubble(candidate, liquid_iso, liquid_branches)
                    return _bubble_result(candidate, liquid_iso, liquid_branches, model)
                end
                push!(candidates, candidate)
            end
        end
        # Ideal-vapor fugacity weights give another composition estimate,
        # without requiring a critical-property database.
        try
            eta_l = _eta_for(liquid_iso, liquid_branches, exp(u), :liquid)
            liquid = _fugacity(liquid_iso, eta_l, model)
            q = clamp(qx + liquid.lnphi[1] - liquid.lnphi[2], -690.0, 690.0)
            candidate = _try_bubble_eval(u, q, liquid_iso, liquid_branches, model)
            if candidate !== nothing
                if _acceptable_bubble(candidate, liquid_iso, liquid_branches)
                    return _bubble_result(candidate, liquid_iso, liquid_branches, model)
                end
                push!(candidates, candidate)
            end
        catch err
            err isa ConvergenceError || rethrow()
        end
    end

    sort!(candidates; by=result -> result.score)
    used = Tuple{Float64,Float64}[]
    for candidate in candidates
        any(old -> abs(candidate.u - old[1]) < 0.2 &&
                   abs(candidate.q - old[2]) < 0.4, used) && continue
        push!(used, (candidate.u, candidate.q))
        result = _bubble_newton(candidate.u, candidate.q,
                                liquid_iso, liquid_branches, model)
        result === nothing ||
            return _bubble_result(result, liquid_iso, liquid_branches, model)
        length(used) >= 20 && break
    end
    throw(ConvergenceError("no distinct binary bubble point converged at the specified temperature and liquid composition"))
end

end # module