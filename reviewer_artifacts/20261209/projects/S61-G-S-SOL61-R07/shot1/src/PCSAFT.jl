module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
const PI = Float64(pi)
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = PI / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-9)

# Full precision coefficients from Gross's supplied PERTPAR routine.
# Each row contains the constant, first chain correction, and second
# chain correction for the corresponding power of packing fraction.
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

# Scalar forward differentiation, carrying the value and the first and
# second derivatives with respect to one independent variable.
# This differentiates the same Helmholtz expression for every property.
struct _Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::_Jet, b::Real) = _Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, -a.d, -a.dd)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = _Jet(a.v - b, a.d, a.dd)
Base.:-(a::Real, b::_Jet) = a + (-b)

Base.:*(a::_Jet, b::_Jet) = _Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd
)
Base.:*(a::_Jet, b::Real) = _Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::_Jet) = b * a

Base.inv(a::_Jet) = _Jet(
    inv(a.v),
    -a.d / a.v^2,
    2.0 * a.d^2 / a.v^3 - a.dd / a.v^2
)
Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = _Jet(a.v / b, a.d / b, a.dd / b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0, 0.0, 0.0)
    n == 1 && return a
    return _Jet(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd +
        n * (n - 1) * a.v^(n - 2) * a.d^2
    )
end

function Base.exp(a::_Jet)
    e = exp(a.v)
    return _Jet(e, e * a.d, e * (a.dd + a.d^2))
end

Base.log(a::_Jet) = _Jet(
    log(a.v), a.d / a.v, a.dd / a.v - a.d^2 / a.v^2
)

function Base.log1p(a::_Jet)
    u = 1.0 + a.v
    return _Jet(log1p(a.v), a.d / u, a.dd / u - a.d^2 / u^2)
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, label)
    if !(v isa AbstractVector || v isa Tuple)
        throw(ArgumentError("$label must be a vector"))
    end
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$label must contain finite values"))
    return w
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    w = Float64(v)
    isfinite(w) && w > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return w
end

function _validated(x, m, sigma, epsilon, kij)
    xv = _vector(x, "composition")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(xv) == n && length(sv) == n && length(ev) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("energy parameters must be positive"))
    all(v -> 0.0 <= v <= 1.0, xv) ||
        throw(ArgumentError("mole fractions must lie in [0, 1]"))
    total = sum(xv)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= total

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * (kv[i, j] + kv[j, i])
            kv[i, j] = average
            kv[j, i] = average
        end
    end
    return _Model(mv, sv, ev, kv), xv
end

function _masses(mass, n)
    v = _vector(mass, "molar_mass_g_mol")
    length(v) == n ||
        throw(ArgumentError("molar mass vector has the wrong length"))
    all(w -> w > 0.0, v) ||
        throw(ArgumentError("molar masses must be positive"))
    return v
end

# Temperature and composition may carry derivative seeds here.
function _context(model::_Model, T, x)
    n = length(model.m)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    mbar = 0.0
    c0 = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        weight = x[i] * model.m[i]
        mbar += weight
        c0 += weight
        c1 += weight * d[i]
        c2 += weight * d[i]^2
        c3 += weight * d[i]^3
    end
    c0 *= PI / 6.0
    c1 *= PI / 6.0
    c2 *= PI / 6.0
    c3 *= PI / 6.0

    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = ntuple(i -> AP[i][1] + f1 * AP[i][2] + f2 * AP[i][3], 7)
    b = ntuple(i -> BP[i][1] + f1 * BP[i][2] + f2 * BP[i][3], 7)

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (model.sigma[i] + model.sigma[j])
        eij = sqrt(model.epsilon[i] * model.epsilon[j]) *
              (1.0 - model.kij[i, j])
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        reduced_energy = eij / T
        order1 += weight * reduced_energy
        order2 += weight * reduced_energy^2
    end

    return (x=x, m=model.m, d=d, mbar=mbar,
            c0=c0, c1=c1, c2=c2, c3=c3,
            a=a, b=b, order1=order1, order2=order2)
end

# a = Ares/(nRT), with rhoA in molecules per angstrom cubed.
function _helmholtz(ctx, rhoA)
    eta = ctx.c3 * rhoA
    u = 1.0 - eta
    zeta2 = ctx.c2 * rhoA

    # Algebraically equivalent to A.6, but regular at zero density.
    h1 = 3.0 * ctx.c1 * ctx.c2 / (ctx.c0 * ctx.c3)
    h2 = ctx.c2^3 / (ctx.c0 * ctx.c3^2)
    ahs = h1 * eta / u + h2 * eta / u^2 +
          (h2 - 1.0) * log1p(-eta)

    ahc = ctx.mbar * ahs
    for i in eachindex(ctx.x)
        contact_length = 0.5 * ctx.d[i]
        gm1 = eta / u + 3.0 * contact_length * zeta2 / u^2 +
              2.0 * (contact_length * zeta2)^2 / u^3
        ahc -= ctx.x[i] * (ctx.m[i] - 1.0) * log1p(gm1)
    end

    I1 = ctx.a[7]
    I2 = ctx.b[7]
    for i in 6:-1:1
        I1 = I1 * eta + ctx.a[i]
        I2 = I2 * eta + ctx.b[i]
    end

    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (u * (2.0 - eta))^2
    # Corrected inverse in A.11, also present in the supplied Fortran.
    C1 = inv(1.0 + ctx.mbar * f + (1.0 - ctx.mbar) * g)
    adisp = -2.0 * PI * rhoA * I1 * ctx.order1 -
            PI * rhoA * ctx.mbar * C1 * I2 * ctx.order2
    return ahc + adisp
end

function _eta_reduced(ctx, eta::Float64)
    seed = _Jet(eta, 1.0, 0.0)
    a = _helmholtz(ctx, seed / ctx.c3)
    Z = 1.0 + eta * a.d
    slope = 1.0 + 2.0 * eta * a.d + eta^2 * a.dd
    return (a=a.v, Z=Z, slope=slope)
end

function _eta_eval(ctx, T, eta::Float64)
    r = _eta_reduced(ctx, eta)
    rho = eta / (ctx.c3 * NUMBER_DENSITY_FACTOR)
    return (eta=eta, rho_mol_m3=rho, a=r.a, Z=r.Z,
            P_Pa=rho * R * T * r.Z, slope=r.slope)
end

_slope(ctx, eta) = _eta_reduced(ctx, Float64(eta)).slope

function _bisect_zero(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) || return 0.5 * (lo + hi)
    for iteration in 1:100
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
        if hi - lo <= 4.0e-14 * max(abs(lo), abs(hi), 1.0e-14)
            break
        end
    end
    return 0.5 * (lo + hi)
end

function _extremum(f, lo, hi, minimize)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    direction = minimize ? 1.0 : -1.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa = direction * f(a)
    fb = direction * f(b)
    for iteration in 1:55
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - ratio * (hi - lo)
            fa = direction * f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + ratio * (hi - lo)
            fb = direction * f(b)
        end
    end
    return 0.5 * (lo + hi)
end

# Find mechanical spinodals. Local extremum refinement helps identify
# narrow unstable intervals near a critical point.
function _spinodals(ctx)
    grid = vcat(
        [0.0],
        exp.(collect(range(log(1.0e-14), log(0.05), length=150))),
        collect(range(0.05, ETA_MAX, length=750))
    )
    sort!(grid)
    unique!(grid)
    values = [_slope(ctx, e) for e in grid]
    all(isfinite, values) || return nothing

    extra = Float64[]
    f = e -> _slope(ctx, e)
    for i in 2:(length(grid) - 1)
        ismin = values[i] < values[i - 1] && values[i] <= values[i + 1]
        ismax = values[i] > values[i - 1] && values[i] >= values[i + 1]
        if ismin || ismax
            e = _extremum(f, grid[i - 1], grid[i + 1], ismin)
            isfinite(f(e)) && push!(extra, e)
        end
    end
    append!(grid, extra)
    sort!(grid)
    unique!(grid)
    values = [f(e) for e in grid]

    spins = Float64[]
    for i in 1:(length(grid) - 1)
        if values[i] == 0.0 && grid[i] > 0.0
            push!(spins, grid[i])
        elseif signbit(values[i]) != signbit(values[i + 1])
            push!(spins, _bisect_zero(f, grid[i], grid[i + 1]))
        end
    end
    sort!(spins)
    answer = Float64[]
    for e in spins
        if isempty(answer) ||
           abs(e - answer[end]) > 2.0e-12 * max(abs(e), 1.0e-8)
            push!(answer, e)
        end
    end
    return answer
end

function _branches(ctx, T)
    spins = _spinodals(ctx)
    spins === nothing && return NamedTuple[]
    bounds = vcat([0.0], spins, [ETA_MAX])
    branches = NamedTuple[]
    for i in 1:(length(bounds) - 1)
        lo = bounds[i]
        hi = bounds[i + 1]
        hi > lo || continue
        _slope(ctx, 0.5 * (lo + hi)) > 0.0 || continue
        plo = _eta_eval(ctx, T, lo).P_Pa
        phi = _eta_eval(ctx, T, hi).P_Pa
        if isfinite(plo) && isfinite(phi) && phi >= plo
            push!(branches, (lo=lo, hi=hi, plo=plo, phi=phi))
        end
    end
    return branches
end

function _solve_eta(ctx, T, P, branch)
    lo = branch.lo
    hi = branch.hi
    flo = branch.plo - P
    fhi = branch.phi - P
    flo <= 0.0 && fhi >= 0.0 || return nothing
    prefactor = R * T / (ctx.c3 * NUMBER_DENSITY_FACTOR)
    ideal = P / prefactor
    eta = lo < ideal < hi ? ideal : 0.5 * (lo + hi)

    for iteration in 1:140
        result = _eta_eval(ctx, T, eta)
        residual = result.P_Pa - P
        roundoff = 32.0 * eps(Float64) * prefactor *
                   max(eta, 1.0e-300) * (1.0 + abs(result.Z - 1.0))
        tolerance = max(2.0e-11 * P, roundoff)
        if isfinite(residual) && abs(residual) <= tolerance
            return result
        end
        if !isfinite(residual)
            return nothing
        elseif residual > 0.0
            hi = eta
        else
            lo = eta
        end
        derivative = prefactor * result.slope
        candidate = eta - residual / derivative
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = 0.5 * (lo + hi)
        end
        candidate == eta && return nothing
        eta = candidate
    end
    return nothing
end

function _roots(ctx, T, P, branches=_branches(ctx, T))
    roots = NamedTuple[]
    for branch in branches
        if branch.plo <= P <= branch.phi
            root = _solve_eta(ctx, T, P, branch)
            if root !== nothing && root.eta > 0.0 && root.Z > 0.0 &&
               root.slope >= -1.0e-8
                if isempty(roots) ||
                   abs(root.eta - roots[end].eta) >
                   1.0e-10 * max(root.eta, 1.0e-12)
                    push!(roots, root)
                end
            end
        end
    end
    sort!(roots, by=r -> r.eta)
    return roots
end

_reduced_g(root) = root.a + root.Z - 1.0 - log(root.Z)

# Residual chemical potentials at fixed T and density.
# The binary composition derivative is along (x1 + dx, x2 - dx).
# This is equivalent to the unconstrained derivatives in A.33 after
# subtracting their composition-weighted mean.
function _chemical(model, T, x, ctx, eta)
    result = _eta_eval(ctx, T, eta)
    common = result.a + result.Z - 1.0
    if length(x) == 1
        return (state=result, mu=[common])
    end
    xd = [_Jet(x[1], 1.0, 0.0), _Jet(x[2], -1.0, 0.0)]
    cx = _context(model, T, xd)
    rhoA = result.rho_mol_m3 * NUMBER_DENSITY_FACTOR
    derivative = _helmholtz(cx, rhoA).d
    mu = [common + x[2] * derivative, common - x[1] * derivative]
    return (state=result, mu=mu)
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN,
            Gres_J_mol=NaN, lnphi=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Zero density
returns the ideal-gas limiting values. Negative pressure or a negative
mechanical slope can occur in an unstable region; `mechanically_stable`
reports the slope separately from successful numerical evaluation.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    model, xv = _validated(x, m, sigma_A, epsilon_K, kij)
    ctx = _context(model, T, xv)
    eta = ctx.c3 * rho * NUMBER_DENSITY_FACTOR
    0.0 <= eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the supported segment packing limit"))
    result = _eta_eval(ctx, T, eta)
    good = all(isfinite, (result.P_Pa, result.Z, result.a, result.slope))
    return (P_Pa=result.P_Pa, Z=result.Z,
            Ares_J_mol=R * T * result.a,
            converged=good, eta=eta,
            mechanically_stable=good && result.slope >= 0.0,
            dP_drho_mol_m3=R * T * result.slope)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the root with minimum residual molar Gibbs energy.
All residual properties are molar. `Sres_J_mol_K` uses the ideal gas at
the same T, density, and composition, matching the public entropy
convention. `Sres_TP_J_mol_K` uses the ideal gas at the same T, P, and
composition and equals `Sres_J_mol_K + R*log(Z)`, as in A.47.
`Gres_J_mol` uses the same-T,P reference and equals Hres - T*Sres_TP.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    model, xv = _validated(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xv))
    choice = lowercase(string(phase))
    choice in ("vapor", "liquid", "stable") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    ctx = _context(model, T, xv)
    roots = _roots(ctx, T, P)
    isempty(roots) &&
        return _state_failure(length(xv), "No converged mechanically stable density root")

    index = if choice == "vapor"
        1
    elseif choice == "liquid"
        length(roots)
    else
        argmin([_reduced_g(r) for r in roots])
    end
    root = roots[index]
    chemical = _chemical(model, T, xv, ctx, root.eta)
    lnphi = chemical.mu .- log(root.Z)

    # Differentiate at fixed molecular number density, not fixed eta.
    td = _Jet(T, 1.0, 0.0)
    thermal_ctx = _context(model, td, xv)
    rhoA = root.rho_mol_m3 * NUMBER_DENSITY_FACTOR
    dadt = _helmholtz(thermal_ctx, rhoA).d
    A = R * T * root.a
    H = R * T * (-T * dadt + root.Z - 1.0)
    # Public Sres is the same-density residual entropy: -d(Ares)/dT.
    # A.47 converts it to the same-pressure residual entropy.
    S = R * (-T * dadt - root.a)
    S_TP = S + R * log(root.Z)
    G = R * T * _reduced_g(root)
    density_mass = root.rho_mol_m3 * sum(xv .* mass) / 1000.0

    good = all(isfinite, (root.rho_mol_m3, root.Z, A, H, S, S_TP, G,
                         density_mass)) && all(isfinite, lnphi)
    good || return _state_failure(length(xv), "Nonfinite thermodynamic property")

    return (rho_mol_m3=root.rho_mol_m3, rho_kg_m3=density_mass,
            Z=root.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_TP_J_mol_K=S_TP,
            Gres_J_mol=G, lnphi=lnphi,
            converged=true, eta=root.eta,
            P_evaluated_Pa=root.P_Pa, density_root_count=length(roots),
            phase=choice, mechanically_stable=true)
end

# Pure saturation supplies endpoint results and parameterized initial
# guesses for binary coexistence. No compound-name data are used.
function _pure_saturation(ctx, T)
    branches = _branches(ctx, T)
    length(branches) >= 2 || return nothing
    vapor = first(branches)
    liquid = last(branches)
    pmax = min(vapor.phi, liquid.phi)
    pmin = max(vapor.plo, liquid.plo, 0.0)
    isfinite(pmax) && pmax > pmin && pmax > 0.0 || return nothing
    span = pmax - pmin
    lower = pmin > 0.0 ? pmin + 1.0e-9 * span : pmax * 1.0e-18
    upper = pmax - 1.0e-9 * span
    0.0 < lower < upper || return nothing

    function difference(P)
        roots = _roots(ctx, T, P, branches)
        length(roots) >= 2 || return nothing
        rV = first(roots)
        rL = last(roots)
        return (delta=_reduced_g(rL) - _reduced_g(rV), liquid=rL, vapor=rV)
    end

    previous = nothing
    previous_p = lower
    for P in exp.(collect(range(log(lower), log(upper), length=150)))
        value = difference(P)
        value === nothing && continue
        if previous !== nothing &&
           (value.delta == 0.0 ||
            signbit(value.delta) != signbit(previous.delta))
            lo = previous_p
            hi = P
            flo = previous.delta
            latest = value
            middle = P
            for iteration in 1:100
                middle = exp(0.5 * (log(lo) + log(hi)))
                next = difference(middle)
                next === nothing && return nothing
                latest = next
                if abs(next.delta) <= 2.0e-10 ||
                   log(hi / lo) <= 2.0e-11
                    return (P_Pa=middle, liquid=latest.liquid, vapor=latest.vapor)
                end
                if signbit(next.delta) == signbit(flo)
                    lo = middle
                    flo = next.delta
                else
                    hi = middle
                end
            end
            abs(latest.delta) < 1.0e-7 || return nothing
            return (P_Pa=middle, liquid=latest.liquid, vapor=latest.vapor)
        end
        previous = value
        previous_p = P
    end
    return nothing
end

function _logistic(u)
    if u >= 0.0
        e = exp(-u)
        return 1.0 / (1.0 + e)
    end
    e = exp(u)
    return e / (1.0 + e)
end

function _fractions(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    end
    e = exp(w)
    return [e / (1.0 + e), 1.0 / (1.0 + e)]
end

_pack(u) = ETA_MAX * _logistic(u)
_pack_logit(eta) = log(eta / (ETA_MAX - eta))

# Equal total chemical potentials and pressure at independent densities.
# Chemical-potential equality avoids requiring positive pressure during
# the Newton iteration, where a liquid trial can be under tension.
function _bubble_residual(model, T, x, ctxL, variables)
    all(isfinite, variables) || return nothing
    maximum(abs, variables) <= 650.0 || return nothing
    etaL = _pack(variables[1])
    etaV = _pack(variables[2])
    0.0 < etaV < etaL < ETA_MAX || return nothing
    etaL - etaV > 1.0e-7 || return nothing
    y = _fractions(variables[3])
    ctxV = _context(model, T, y)
    L = _chemical(model, T, x, ctxL, etaL)
    V = _chemical(model, T, y, ctxV, etaV)
    rhoL = L.state.rho_mol_m3
    rhoV = V.state.rho_mol_m3
    rhoL > 0.0 && rhoV > 0.0 || return nothing
    log_density_ratio = log(rhoL) - log(rhoV)
    r1 = log_density_ratio + log(x[1]) - log(y[1]) + L.mu[1] - V.mu[1]
    r2 = log_density_ratio + log(x[2]) - log(y[2]) + L.mu[2] - V.mu[2]
    r3 = L.state.Z - (rhoV / rhoL) * V.state.Z
    r = [r1, r2, r3]
    all(isfinite, r) || return nothing
    return (r=r, etaL=etaL, etaV=etaV, y=y,
            rhoL=rhoL, rhoV=rhoV, PL=L.state.P_Pa, PV=V.state.P_Pa,
            slopeL=L.state.slope, slopeV=V.state.slope)
end

function _bubble_converged(value, ctxL, T)
    value.PL > 0.0 && value.PV > 0.0 || return false
    value.slopeL > 0.0 && value.slopeV > 0.0 || return false
    max(abs(value.r[1]), abs(value.r[2])) <= 5.0e-9 || return false
    prefactor = R * T / (ctxL.c3 * NUMBER_DENSITY_FACTOR)
    roundoff = 128.0 * eps(Float64) * prefactor * value.etaL
    pressure = 0.5 * (value.PL + value.PV)
    return abs(value.PL - value.PV) <= max(2.0e-7 * pressure, roundoff)
end

function _bubble_newton(model, T, x, ctxL, seed)
    etaL, etaV, y1 = seed
    variables = [_pack_logit(etaL), _pack_logit(etaV),
                 log(y1 / (1.0 - y1))]
    for iteration in 1:100
        value = _bubble_residual(model, T, x, ctxL, variables)
        value === nothing && return nothing
        _bubble_converged(value, ctxL, T) && return value
        oldnorm = norm(value.r)
        J = Matrix{Float64}(undef, 3, 3)
        for j in 1:3
            h = 2.0e-5
            plus = copy(variables)
            minus = copy(variables)
            plus[j] += h
            minus[j] -= h
            rp = _bubble_residual(model, T, x, ctxL, plus)
            rm = _bubble_residual(model, T, x, ctxL, minus)
            if rp !== nothing && rm !== nothing
                J[:, j] = (rp.r - rm.r) / (2.0 * h)
            elseif rp !== nothing
                J[:, j] = (rp.r - value.r) / h
            elseif rm !== nothing
                J[:, j] = (value.r - rm.r) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ value.r)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs, step)
        largest > 8.0 && (step .*= 8.0 / largest)

        accepted = false
        alpha = 1.0
        for backtrack in 1:28
            trial_variables = variables + alpha * step
            trial = _bubble_residual(model, T, x, ctxL, trial_variables)
            if trial !== nothing &&
               (_bubble_converged(trial, ctxL, T) ||
                norm(trial.r) < oldnorm * (1.0 - 1.0e-4 * alpha))
                variables = trial_variables
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_result(value)
    y = value.y / sum(value.y)
    return (P_Pa=0.5 * (value.PL + value.PV), y_vapor=y,
            rho_liquid_mol_m3=value.rhoL,
            rho_vapor_mol_m3=value.rhoV, converged=true,
            eta_liquid=value.etaL, eta_vapor=value.etaV,
            chemical_potential_residual=maximum(abs, value.r[1:2]),
            pressure_residual_Pa=abs(value.PL - value.PV))
end

function _bubble_branch_check(model, T, x, ctxL, branchesL, value)
    P = 0.5 * (value.PL + value.PV)
    rootsL = _roots(ctxL, T, P, branchesL)
    ctxV = _context(model, T, value.y)
    rootsV = _roots(ctxV, T, P)
    isempty(rootsL) && return false
    isempty(rootsV) && return false
    matchL = abs(last(rootsL).eta - value.etaL) <=
             2.0e-6 * max(value.etaL, 1.0e-8)
    matchV = abs(first(rootsV).eta - value.etaV) <=
             2.0e-6 * max(value.etaV, 1.0e-8)
    return matchL && matchV
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point. The unknown vapor composition and both
phase densities satisfy chemical-potential and pressure equality.
Packing fractions, compositions, and mechanical stability are checked.
Pure endpoints are evaluated by pure-fluid saturation. A scalar
`x_liquid` is accepted as shorthand for `[x_liquid, 1-x_liquid]`.
Failure, including absence of a resolved two-phase solution, returns
`converged=false` with NaN result fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    xin = x_liquid isa Real ? [x_liquid, 1.0 - x_liquid] : x_liquid
    model, x = _validated(xin, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter sets"))
    _masses(molar_mass_g_mol, 2)
    ctxL = _context(model, T, x)

    if x[1] == 0.0 || x[2] == 0.0
        saturation = _pure_saturation(ctxL, T)
        saturation === nothing &&
            return _bubble_failure("No resolved pure-fluid saturation at this temperature")
        return (P_Pa=saturation.P_Pa, y_vapor=copy(x),
                rho_liquid_mol_m3=saturation.liquid.rho_mol_m3,
                rho_vapor_mol_m3=saturation.vapor.rho_mol_m3,
                converged=true, eta_liquid=saturation.liquid.eta,
                eta_vapor=saturation.vapor.eta)
    end

    branchesL = _branches(ctxL, T)
    isempty(branchesL) &&
        return _bubble_failure("No resolved liquid density branch")

    volatility = zeros(2)
    for i in 1:2
        pure_model = _Model([model.m[i]], [model.sigma[i]],
                            [model.epsilon[i]], zeros(1, 1))
        pure_ctx = _context(pure_model, T, [1.0])
        saturation = _pure_saturation(pure_ctx, T)
        volatility[i] = saturation === nothing ?
            0.1 * R * T / (pure_ctx.c3 * NUMBER_DENSITY_FACTOR) :
            saturation.P_Pa
    end
    pguess = sum(x .* volatility)
    yguess = clamp(x[1] * volatility[1] / pguess, 1.0e-10, 1.0 - 1.0e-10)
    seeds = Tuple{Float64, Float64, Float64}[]

    # Pure saturation estimates are initial guesses only.
    for factor in (1.0, 0.2, 3.0)
        P = pguess * factor
        rootsL = _roots(ctxL, T, P, branchesL)
        etaL = !isempty(rootsL) && last(rootsL).eta > 0.18 ?
               last(rootsL).eta : 0.42
        y = [yguess, 1.0 - yguess]
        ctxV = _context(model, T, y)
        rootsV = _roots(ctxV, T, P)
        etaV = isempty(rootsV) ?
               P * ctxV.c3 * NUMBER_DENSITY_FACTOR / (R * T) :
               first(rootsV).eta
        etaL = clamp(etaL, 0.20, ETA_MAX * 0.92)
        etaV = clamp(etaV, 1.0e-14, min(0.20, 0.75 * etaL))
        push!(seeds, (etaL, etaV, yguess))
    end

    # Independent multistart guesses cover asymmetric mixtures and
    # conditions where a component itself is supercritical.
    compositions = unique([yguess, 0.99, 0.90, 0.50, 0.10, 0.01, x[1]])
    for y in compositions
        for etaV in (1.0e-5, 0.001, 0.02, 0.08, 0.16)
            for etaL in (0.35, 0.50)
                push!(seeds, (etaL, etaV, clamp(y, 1.0e-12, 1.0 - 1.0e-12)))
            end
        end
    end

    for seed in seeds
        value = _bubble_newton(model, T, x, ctxL, seed)
        if value !== nothing &&
           _bubble_branch_check(model, T, x, ctxL, branchesL, value)
            return _bubble_result(value)
        end
    end
    return _bubble_failure(
        "No converged distinct vapor/liquid bubble point; the condition may be single phase")
end

end