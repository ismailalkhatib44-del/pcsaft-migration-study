module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM_M = 1.0e-10
const K_B = R / N_A
# Molecular number density in Å^-3 per molar density in mol/m^3.
const NUMBER_FACTOR = N_A * ANGSTROM_M^3
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Each row corresponds to power 0:6.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B_COEFF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# A scalar second-order differentiation type. d2 is an ordinary second
# derivative, not a Taylor coefficient. It is internal to this module.
struct Jet
    value::Float64
    d1::Float64
    d2::Float64
end

Jet(a::Real) = Jet(Float64(a), 0.0, 0.0)
Base.zero(::Jet) = Jet(0.0)
Base.:+(a::Jet, b::Jet) =
    Jet(a.value + b.value, a.d1 + b.d1, a.d2 + b.d2)
Base.:+(a::Jet, b::Real) =
    Jet(a.value + b, a.d1, a.d2)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.value, -a.d1, -a.d2)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)
Base.:*(a::Jet, b::Jet) = Jet(
    a.value * b.value,
    a.d1 * b.value + a.value * b.d1,
    a.d2 * b.value + 2.0 * a.d1 * b.d1 + a.value * b.d2,
)
Base.:*(a::Jet, b::Real) =
    Jet(a.value * b, a.d1 * b, a.d2 * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    t = inv(a.value)
    Jet(t, -a.d1 * t^2, 2.0 * a.d1^2 * t^3 - a.d2 * t^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) =
    Jet(a.value / b, a.d1 / b, a.d2 / b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    Jet(
        a.value^n,
        n * a.value^(n - 1) * a.d1,
        n * a.value^(n - 1) * a.d2 +
        n * (n - 1) * a.value^(n - 2) * a.d1^2,
    )
end

Base.exp(a::Jet) = begin
    t = exp(a.value)
    Jet(t, t * a.d1, t * (a.d2 + a.d1^2))
end

Base.log(a::Jet) = Jet(
    log(a.value),
    a.d1 / a.value,
    a.d2 / a.value - (a.d1 / a.value)^2,
)

Base.log1p(a::Jet) = begin
    t = 1.0 + a.value
    Jet(log1p(a.value), a.d1 / t, a.d2 / t - (a.d1 / t)^2)
end

_value(a::Real) = Float64(a)
_value(a::Jet) = a.value

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _scalar(a, name; positive=false, nonnegative=false)
    a isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(a)
    isfinite(z) || throw(ArgumentError("$name must be finite"))
    positive && z <= 0.0 &&
        throw(ArgumentError("$name must be positive"))
    nonnegative && z < 0.0 &&
        throw(ArgumentError("$name must be nonnegative"))
    z
end

function _vector(a, name)
    (a isa AbstractVector || a isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, a) ||
        throw(ArgumentError("$name must contain real values"))
    v = Float64.(collect(a))
    all(isfinite, v) ||
        throw(ArgumentError("$name must contain finite values"))
    v
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    # Remove only rounding-level discrepancies after validation.
    xx ./= total

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("parameter and composition lengths differ"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("segment energies must be nonnegative"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real values"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            tol = 1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i]))
            abs(kk[i, j] - kk[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            z = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = z
            kk[j, i] = z
        end
    end
    Model(mm, ss, ee, kk), xx
end

function _masses(molar_mass, n)
    masses = _vector(molar_mass, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar mass and composition lengths differ"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    masses
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    String(phase)
end

# This function deliberately does not normalize x. Composition derivatives
# in the chemical potential require independent x_i at fixed number density.
function _context(model::Model, T, x)
    n = length(model.m)
    d = ntuple(i -> model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)), n)

    mbar = 0.0
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        mbar += w
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    s0 *= pi / 6.0
    s1 *= pi / 6.0
    s2 *= pi / 6.0
    s3 *= pi / 6.0

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    aa = ntuple(i -> A_COEFF[i][1] +
        f1 * A_COEFF[i][2] + f2 * A_COEFF[i][3], 7)
    bb = ntuple(i -> B_COEFF[i][1] +
        f1 * B_COEFF[i][2] + f2 * B_COEFF[i][3], 7)

    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * model.sigma[i] + 0.5 * model.sigma[j]
        # Multiplying separate square roots avoids an unnecessary overflow
        # in epsilon_i * epsilon_j.
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
            (1.0 - model.kij[i, j])
        theta = eij / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        e1 += w * theta
        e2 += w * theta^2
    end
    chain = ntuple(i -> x[i] * (model.m[i] - 1.0), n)
    (
        mbar=mbar, d=d, s0=s0, s1=s1, s2=s2, s3=s3,
        aa=aa, bb=bb, e1=e1, e2=e2, chain=chain,
    )
end

function _valid_context(c)
    scalars = (c.mbar, c.s0, c.s1, c.s2, c.s3, c.e1, c.e2)
    all(v -> isfinite(_value(v)), scalars) &&
        _value(c.s0) > 0.0 && _value(c.s3) > 0.0 &&
        all(v -> isfinite(_value(v)) && _value(v) > 0.0, c.d) &&
        all(v -> isfinite(_value(v)), c.aa) &&
        all(v -> isfinite(_value(v)), c.bb)
end

function _polynomial(coeff, eta)
    z = coeff[7]
    for i in 6:-1:1
        z = z * eta + coeff[i]
    end
    z
end

# Reduced residual Helmholtz energy Ares/(RT). Number density is in Å^-3.
# The hard-sphere expression is algebraically rearranged to remove divisions
# by number density and to provide a smooth, exact zero-density limit.
function _helmholtz(c, number_density)
    eta = number_density * c.s3
    u = 1.0 - eta
    z2 = number_density * c.s2

    ahs = 3.0 * number_density * c.s1 * c.s2 / (c.s0 * u) +
        number_density * c.s2^3 / (c.s0 * c.s3 * u^2) +
        (c.s2^3 / (c.s0 * c.s3^2) - 1.0) * log1p(-eta)

    ahc = c.mbar * ahs
    for i in eachindex(c.d)
        di = c.d[i]
        g = inv(u) + 1.5 * di * z2 / u^2 +
            0.5 * di^2 * z2^2 / u^3
        ahc -= c.chain[i] * log(g)
    end

    i1 = _polynomial(c.aa, eta)
    i2 = _polynomial(c.bb, eta)
    c1 = inv(
        1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - c.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u^2 * (2.0 - eta)^2),
    )
    adisp = -2.0 * pi * number_density * i1 * c.e1 -
        pi * number_density * c.mbar * c1 * i2 * c.e2
    ahc + adisp
end

struct DensityState
    eta::Float64
    rho::Float64
    P::Float64
    Z::Float64
    a::Float64
    q::Float64
    dpdeta::Float64
end

function _at_eta(c, T::Float64, eta::Float64)
    number_density = eta / c.s3
    # Differentiation variable is log(number density).
    a = _helmholtz(c, Jet(number_density, number_density, number_density))
    Z = 1.0 + a.d1
    q = Z + a.d2
    rho = number_density / NUMBER_FACTOR
    P = rho * R * T * Z
    dpdeta = R * T / (NUMBER_FACTOR * c.s3) * q
    DensityState(eta, rho, P, Z, a.value, q, dpdeta)
end

_finite(s::DensityState) =
    all(isfinite, (s.eta, s.rho, s.P, s.Z, s.a, s.q, s.dpdeta))

function _q_minimum(c, T, left, right)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = left
    b = right
    p = b - ratio * (b - a)
    q = a + ratio * (b - a)
    fp = _at_eta(c, T, p).q
    fq = _at_eta(c, T, q).q
    for unused in 1:55
        (isfinite(fp) && isfinite(fq)) || return nothing
        if fp < fq
            b = q
            q = p
            fq = fp
            p = b - ratio * (b - a)
            fp = _at_eta(c, T, p).q
        else
            a = p
            p = q
            fp = fq
            q = a + ratio * (b - a)
            fq = _at_eta(c, T, q).q
        end
    end
    fp < fq ? p : q
end

function _spinodal_root(c, T, a, b, fa)
    for unused in 1:100
        mid = 0.5 * (a + b)
        fm = _at_eta(c, T, mid).q
        isfinite(fm) || return nothing
        if fm == 0.0 || b - a <= 2.0e-13 * max(mid, 1.0e-8)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
        end
    end
    0.5 * (a + b)
end

# Find extrema of the pressure isotherm. Refining sampled local minima of q
# catches narrow unstable regions near critical conditions.
function _spinodals(c, T)
    _valid_context(c) || return nothing
    grid = collect(exp.(range(log(1.0e-14), log(0.02), length=100)))
    append!(grid, collect(range(0.02, ETA_MAX, length=641)))
    sort!(grid)
    unique!(grid)
    values = [_at_eta(c, T, eta).q for eta in grid]
    all(isfinite, values) || return nothing

    additions = Float64[]
    for i in 2:(length(grid) - 1)
        if values[i] < values[i - 1] && values[i] < values[i + 1]
            z = _q_minimum(c, T, grid[i - 1], grid[i + 1])
            z === nothing && return nothing
            qz = _at_eta(c, T, z).q
            isfinite(qz) || return nothing
            qz < 0.0 && push!(additions, z)
        end
    end
    append!(grid, additions)
    sort!(grid)
    unique!(grid)

    result = Float64[]
    lasteta = grid[1]
    lastq = _at_eta(c, T, lasteta).q
    for eta in grid[2:end]
        q = _at_eta(c, T, eta).q
        isfinite(q) || return nothing
        if lastq == 0.0
            push!(result, lasteta)
        elseif q != 0.0 && signbit(q) != signbit(lastq)
            root = _spinodal_root(c, T, lasteta, eta, lastq)
            root === nothing && return nothing
            push!(result, root)
        end
        lasteta = eta
        lastq = q
    end
    lastq == 0.0 && push!(result, lasteta)
    sort!(result)
    filtered = Float64[]
    for eta in result
        if isempty(filtered) ||
                abs(eta - filtered[end]) > 1.0e-9 * max(eta, filtered[end])
            push!(filtered, eta)
        end
    end
    filtered
end

function _bracket_mid(a, b)
    if a > 0.0 && log(b) - log(a) > log(4.0)
        return exp(0.5 * (log(a) + log(b)))
    end
    0.5 * (a + b)
end

function _pressure_root(c, T, P, left, right)
    a = left
    b = right
    sa = _at_eta(c, T, a)
    sb = _at_eta(c, T, b)
    (_finite(sa) && _finite(sb)) || return nothing
    fa = sa.P - P
    fb = sb.P - P
    fa == 0.0 && return sa
    fb == 0.0 && return sb
    signbit(fa) != signbit(fb) || return nothing

    ideal_eta = P * NUMBER_FACTOR * c.s3 / (R * T)
    eta = a < ideal_eta < b ? ideal_eta : _bracket_mid(a, b)
    best = sa
    besterror = abs(fa)

    for unused in 1:140
        s = _at_eta(c, T, eta)
        _finite(s) || return nothing
        f = s.P - P
        if abs(f) < besterror
            best = s
            besterror = abs(f)
        end
        abs(f) <= 2.0e-10 * P && return s

        if signbit(f) == signbit(fa)
            a = eta
            fa = f
        else
            b = eta
            fb = f
        end
        candidate = s.dpdeta != 0.0 ? eta - f / s.dpdeta : NaN
        if !isfinite(candidate) || !(a < candidate < b)
            candidate = _bracket_mid(a, b)
        end
        if candidate == eta || candidate == a || candidate == b
            return besterror <= 2.0e-7 * P ? best : nothing
        end
        eta = candidate
    end
    besterror <= 2.0e-7 * P ? best : nothing
end

function _roots(c, T, P, spins)
    bounds = vcat(0.0, spins, ETA_MAX)
    roots = DensityState[]
    for i in 1:(length(bounds) - 1)
        a = bounds[i]
        b = bounds[i + 1]
        sa = _at_eta(c, T, a)
        sb = _at_eta(c, T, b)
        (_finite(sa) && _finite(sb)) || return nothing
        fa = sa.P - P
        fb = sb.P - P
        if fa == 0.0
            a > 0.0 && push!(roots, sa)
        end
        if fb == 0.0
            push!(roots, sb)
        end
        if fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb)
            root = _pressure_root(c, T, P, a, b)
            root === nothing && return nothing
            push!(roots, root)
        end
    end
    sort!(roots, by=s -> s.eta)
    stable = DensityState[]
    for s in roots
        if s.rho > 0.0 && s.Z > 0.0 && s.q > 0.0
            if isempty(stable) ||
                    abs(s.eta - stable[end].eta) >
                    1.0e-8 * max(s.eta, stable[end].eta)
                push!(stable, s)
            end
        end
    end
    stable
end

_gibbs_reduced(s) = s.a + s.Z - 1.0 - log(s.Z)

function _pick(roots, phase)
    (roots === nothing || isempty(roots)) && return nothing
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]
    best = roots[1]
    gbest = _gibbs_reduced(best)
    for s in roots[2:end]
        g = _gibbs_reduced(s)
        if g < gbest
            best = s
            gbest = g
        end
    end
    best
end

function _chemical(model, T, x, s)
    number_density = s.rho * NUMBER_FACTOR
    n = length(x)
    gradient = zeros(Float64, n)
    for k in 1:n
        xd = ntuple(i -> Jet(x[i], i == k ? 1.0 : 0.0, 0.0), n)
        a = _helmholtz(_context(model, T, xd), number_density)
        gradient[k] = a.d1
    end
    weighted = sum(x[i] * gradient[i] for i in 1:n)
    mu = [s.a + s.Z - 1.0 + gradient[i] - weighted for i in 1:n]
    lnphi = [z - log(s.Z) for z in mu]
    (all(isfinite, mu) && all(isfinite, lnphi)) || return nothing
    (mu=mu, lnphi=lnphi)
end

function _failed_state(n, message)
    (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, lnphi=fill(NaN, n),
        mu_res_over_RT=fill(NaN, n), P_Pa=NaN, eta=NaN,
        converged=false, message=message,
    )
end

function _failed_pressure(message)
    (
        P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
        converged=false, message=message,
    )
end

function _failed_bubble(n, message)
    (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are
K, mol/m³, Pa, and J/mol; sigma_A is in Å and epsilon_K is epsilon/k_B in K.
Zero density returns the exact ideal-gas limit. Negative density is invalid.
A finite negative pressure is permitted for a supplied homogeneous density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K"; positive=true)
    rho = _scalar(rho_mol_m3, "rho_mol_m3"; nonnegative=true)
    model, xx = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(model, T, xx)
    _valid_context(c) ||
        return _failed_pressure("parameters exceed the numerical range")
    rho == 0.0 && return (
        P_Pa=0.0, Z=1.0, Ares_J_mol=0.0,
        converged=true, message="zero-density ideal-gas limit",
    )
    eta = rho * NUMBER_FACTOR * c.s3
    (isfinite(eta) && 0.0 < eta < ETA_MAX) ||
        return _failed_pressure("density lies outside the packing-fraction domain")
    s = _at_eta(c, T, eta)
    _finite(s) || return _failed_pressure("nonfinite thermodynamic result")
    (
        P_Pa=s.P, Z=s.Z, Ares_J_mol=R * T * s.a,
        converged=true, message="fixed-density evaluation",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous state with phase "stable", "vapor", or "liquid".
Density is mol/m³. Ares and Hres are J/mol. Sres_J_mol_K uses the
fixed-density ideal-gas reference of the supplied public table;
Sres_PT_J_mol_K uses the same-pressure ideal-gas reference of Appendix A.48.
"stable" compares homogeneous density roots at the supplied composition.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _scalar(T_K, "T_K"; positive=true)
    P = _scalar(P_Pa, "P_Pa"; positive=true)
    ph = _phase(phase)
    model, xx = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    c = _context(model, T, xx)
    _valid_context(c) ||
        return _failed_state(length(xx), "parameters exceed the numerical range")
    spins = _spinodals(c, T)
    spins === nothing &&
        return _failed_state(length(xx), "isotherm analysis failed")
    roots = _roots(c, T, P, spins)
    s = _pick(roots, ph)
    s === nothing &&
        return _failed_state(length(xx), "no converged mechanically stable pressure root")

    chemical = _chemical(model, T, xx, s)
    chemical === nothing &&
        return _failed_state(length(xx), "chemical-potential evaluation failed")
    aT = _helmholtz(
        _context(model, Jet(T, 1.0, 0.0), xx),
        s.rho * NUMBER_FACTOR,
    ).d1
    A = R * T * s.a
    H = R * T * (-T * aT + s.Z - 1.0)
    Sv = -R * (s.a + T * aT)
    Sp = Sv + R * log(s.Z)
    mass = sum(xx[i] * masses[i] for i in eachindex(xx)) * 1.0e-3
    all(isfinite, (A, H, Sv, Sp, mass)) ||
        return _failed_state(length(xx), "caloric evaluation failed")
    (
        rho_mol_m3=s.rho, rho_mass_kg_m3=s.rho * mass, Z=s.Z,
        Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
        Sres_PT_J_mol_K=Sp, lnphi=chemical.lnphi,
        mu_res_over_RT=chemical.mu, P_Pa=s.P, eta=s.eta,
        pressure_residual_Pa=s.P - P,
        density_roots_mol_m3=[z.rho for z in roots],
        converged=true, message="converged",
    )
end

function _pure_model(model, i)
    Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1))
end

function _pure_pair(c, T, P, spins)
    roots = _roots(c, T, P, spins)
    (roots === nothing || length(roots) < 2) && return nothing
    vapor = roots[1]
    liquid = roots[end]
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing
    f = _gibbs_reduced(liquid) - _gibbs_reduced(vapor)
    isfinite(f) || return nothing
    (P=P, liquid=liquid, vapor=vapor, f=f)
end

# Pure saturation uses only EOS spinodals and equal fugacities. No critical
# constants, vapor-pressure correlations, or substance tables are needed.
function _saturation(model, T)
    c = _context(model, T, [1.0])
    _valid_context(c) || return nothing
    spins = _spinodals(c, T)
    (spins === nothing || length(spins) < 2) && return nothing
    upper = _at_eta(c, T, spins[1]).P
    lower_spin = _at_eta(c, T, spins[end]).P
    (isfinite(upper) && upper > max(0.0, lower_spin)) || return nothing
    lower = lower_spin > 0.0 ?
        lower_spin * (1.0 + 1.0e-9) : upper * 1.0e-10
    upper *= 1.0 - 1.0e-9
    (0.0 < lower < upper) || return nothing

    previous = nothing
    for u in range(log(lower), log(upper), length=100)
        pair = _pure_pair(c, T, exp(u), spins)
        pair === nothing && continue
        abs(pair.f) <= 2.0e-9 && return pair
        if previous !== nothing && signbit(previous.f) != signbit(pair.f)
            a = log(previous.P)
            b = log(pair.P)
            fa = previous.f
            best = abs(previous.f) < abs(pair.f) ? previous : pair
            for unused in 1:100
                mid = 0.5 * (a + b)
                current = _pure_pair(c, T, exp(mid), spins)
                current === nothing && return nothing
                abs(current.f) < abs(best.f) && (best = current)
                abs(current.f) <= 2.0e-9 && return current
                if signbit(current.f) == signbit(fa)
                    a = mid
                    fa = current.f
                else
                    b = mid
                end
                if b - a <= 1.0e-12
                    return abs(best.f) <= 1.0e-7 ? best : nothing
                end
            end
            return abs(best.f) <= 1.0e-7 ? best : nothing
        end
        previous = pair
    end
    nothing
end

function _logistic_pair(v)
    if v >= 0.0
        t = exp(-v)
        return [inv(1.0 + t), t / (1.0 + t)]
    end
    t = exp(v)
    [t / (1.0 + t), inv(1.0 + t)]
end

function _bubble_residual(model, T, x, c_liquid, spins_liquid, u, v)
    (isfinite(u) && isfinite(v) && abs(u) < 700.0 && abs(v) < 700.0) ||
        return nothing
    P = exp(u)
    y = _logistic_pair(v)
    all(z -> z > 0.0, y) || return nothing

    roots_l = _roots(c_liquid, T, P, spins_liquid)
    liquid = _pick(roots_l, "liquid")
    liquid === nothing && return nothing
    c_vapor = _context(model, T, y)
    _valid_context(c_vapor) || return nothing
    spins_vapor = _spinodals(c_vapor, T)
    spins_vapor === nothing && return nothing
    roots_v = _roots(c_vapor, T, P, spins_vapor)
    vapor = _pick(roots_v, "vapor")
    vapor === nothing && return nothing
    # This also prevents a solver from claiming convergence to y=x on the
    # same homogeneous phase, which solves fugacity equations trivially.
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing

    chem_l = _chemical(model, T, x, liquid)
    chem_v = _chemical(model, T, y, vapor)
    (chem_l === nothing || chem_v === nothing) && return nothing
    F = (
        log(x[1]) + chem_l.lnphi[1] - log(y[1]) - chem_v.lnphi[1],
        log(x[2]) + chem_l.lnphi[2] - log(y[2]) - chem_v.lnphi[2],
    )
    all(isfinite, F) || return nothing
    (
        P=P, y=y, liquid=liquid, vapor=vapor, F=F,
        lnphi_liquid=chem_l.lnphi, lnphi_vapor=chem_v.lnphi,
    )
end

function _difference(plus, minus, center, h)
    if plus !== nothing && minus !== nothing
        return ((plus.F[1] - minus.F[1]) / (2.0 * h),
                (plus.F[2] - minus.F[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.F[1] - center.F[1]) / h,
                (plus.F[2] - center.F[2]) / h)
    elseif minus !== nothing
        return ((center.F[1] - minus.F[1]) / h,
                (center.F[2] - minus.F[2]) / h)
    end
    nothing
end

# Solve J * step = -F after row scaling.
function _step2(jp, jy, F)
    scale1 = max(abs(jp[1]), abs(jy[1]))
    scale2 = max(abs(jp[2]), abs(jy[2]))
    (scale1 > 0.0 && scale2 > 0.0) || return nothing
    a = jp[1] / scale1
    b = jy[1] / scale1
    c = jp[2] / scale2
    d = jy[2] / scale2
    f1 = F[1] / scale1
    f2 = F[2] / scale2
    determinant = a * d - b * c
    (isfinite(determinant) && abs(determinant) > 1.0e-12) || return nothing
    du = (-f1 * d + b * f2) / determinant
    dv = (-a * f2 + c * f1) / determinant
    (isfinite(du) && isfinite(dv)) || return nothing
    scale = max(1.0, abs(du) / 1.5, abs(dv) / 4.0)
    (du / scale, dv / scale)
end

function _bubble_newton(model, T, x, c_liquid, spins_liquid, u0, v0)
    u = u0
    v = v0
    current = _bubble_residual(model, T, x, c_liquid, spins_liquid, u, v)
    current === nothing && return nothing
    h = 1.0e-4
    for iteration in 1:60
        maximum(abs, current.F) <= 1.0e-8 &&
            return (pair=current, iterations=iteration)
        pp = _bubble_residual(model, T, x, c_liquid, spins_liquid, u + h, v)
        pm = _bubble_residual(model, T, x, c_liquid, spins_liquid, u - h, v)
        yp = _bubble_residual(model, T, x, c_liquid, spins_liquid, u, v + h)
        ym = _bubble_residual(model, T, x, c_liquid, spins_liquid, u, v - h)
        jp = _difference(pp, pm, current, h)
        jy = _difference(yp, ym, current, h)
        (jp === nothing || jy === nothing) && return nothing
        step = _step2(jp, jy, current.F)
        step === nothing && return nothing
        merit = current.F[1]^2 + current.F[2]^2
        lambda = 1.0
        accepted = false
        for unused in 1:20
            trial = _bubble_residual(
                model, T, x, c_liquid, spins_liquid,
                u + lambda * step[1], v + lambda * step[2],
            )
            if trial !== nothing
                trialmerit = trial.F[1]^2 + trial.F[2]^2
                if trialmerit < merit * (1.0 - 1.0e-4 * lambda) ||
                        maximum(abs, trial.F) <= 1.0e-8
                    u += lambda * step[1]
                    v += lambda * step[2]
                    current = trial
                    accepted = true
                    break
                end
            end
            lambda *= 0.5
        end
        accepted || return nothing
    end
    maximum(abs, current.F) <= 1.0e-8 ?
        (pair=current, iterations=60) : nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve a binary isothermal bubble point using equal component fugacities.
Returns pressure in Pa, normalized vapor composition, and both phase molar
densities in mol/m³. Pure endpoints, and a one-component input, use saturation.
Unavailable or unsuccessful coexistence calculations return converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _scalar(T_K, "T_K"; positive=true)
    model, x = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    n = length(x)
    present = findall(z -> z > 0.0, x)
    if length(present) == 1
        i = present[1]
        saturation = _saturation(_pure_model(model, i), T)
        saturation === nothing &&
            return _failed_bubble(n, "no converged pure-component coexistence")
        y = zeros(Float64, n)
        y[i] = 1.0
        return (
            P_Pa=saturation.P, y_vapor=y,
            rho_liquid_mol_m3=saturation.liquid.rho,
            rho_vapor_mol_m3=saturation.vapor.rho,
            fugacity_log_residual=[saturation.f],
            converged=true, message="pure-component saturation",
        )
    end

    c_liquid = _context(model, T, x)
    _valid_context(c_liquid) ||
        return _failed_bubble(n, "parameters exceed the numerical range")
    spins_liquid = _spinodals(c_liquid, T)
    spins_liquid === nothing &&
        return _failed_bubble(n, "liquid isotherm analysis failed")

    pure1 = _saturation(_pure_model(model, 1), T)
    pure2 = _saturation(_pure_model(model, 2), T)
    seeds = Tuple{Float64,Float64}[]
    if pure1 !== nothing && pure2 !== nothing
        P0 = x[1] * pure1.P + x[2] * pure2.P
        v0 = log(x[1]) + log(pure1.P) - log(x[2]) - log(pure2.P)
        push!(seeds, (log(P0), v0))
    end

    base = R * T * 0.02 / (NUMBER_FACTOR * c_liquid.s3)
    lower = 0.0
    if !isempty(spins_liquid)
        pmax = _at_eta(c_liquid, T, spins_liquid[1]).P
        pmin = _at_eta(c_liquid, T, spins_liquid[end]).P
        pmax > 0.0 && (base = pmax)
        lower = max(0.0, pmin)
    end
    (isfinite(base) && base > 0.0 && isfinite(lower)) ||
        return _failed_bubble(n, "cannot construct finite pressure estimates")
    base = max(base, lower * 1.1)

    logit_x = log(x[1]) - log(x[2])
    energy_ratio = max(model.epsilon[2], 1.0e-8) /
        max(model.epsilon[1], 1.0e-8)
    estimate_v = clamp(logit_x + 4.0 * log(energy_ratio), -690.0, 690.0)
    vguesses = Float64[estimate_v, logit_x]
    for fraction in (0.5, 0.9, 0.1, 0.99, 0.01, 0.9999, 0.0001)
        push!(vguesses, log(fraction) - log1p(-fraction))
    end

    pressures = Float64[]
    if pure1 !== nothing && pure2 !== nothing
        push!(pressures, x[1] * pure1.P + x[2] * pure2.P)
    elseif pure1 !== nothing
        push!(pressures, pure1.P)
    elseif pure2 !== nothing
        push!(pressures, pure2.P)
    end
    for fraction in (0.5, 0.8, 0.25, 0.97, 0.1, 0.03, 0.01, 0.002)
        push!(pressures, max(base * fraction, lower * (1.0 + 1.0e-5)))
    end
    for P0 in pressures, v0 in vguesses
        (isfinite(P0) && P0 > 0.0) && push!(seeds, (log(P0), v0))
    end

    for (u0, v0) in seeds
        result = _bubble_newton(model, T, x, c_liquid, spins_liquid, u0, v0)
        result === nothing && continue
        pair = result.pair
        y = pair.y / sum(pair.y)
        return (
            P_Pa=pair.P, y_vapor=y,
            rho_liquid_mol_m3=pair.liquid.rho,
            rho_vapor_mol_m3=pair.vapor.rho,
            lnphi_liquid=pair.lnphi_liquid,
            lnphi_vapor=pair.lnphi_vapor,
            fugacity_log_residual=collect(pair.F),
            iterations=result.iterations,
            converged=true, message="converged binary bubble point",
        )
    end
    _failed_bubble(n, "no distinct-phase bubble point converged from the EOS-based starts")
end

end # module TitanPCSAFT