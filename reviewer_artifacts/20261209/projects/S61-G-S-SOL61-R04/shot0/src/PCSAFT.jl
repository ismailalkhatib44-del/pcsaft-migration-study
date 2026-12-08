module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

import Base: +, -, *, /, ^, inv, exp, log, log1p

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const _NUMBER_FACTOR = AVOGADRO * 1.0e-30
const _ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-10

# Full-precision coefficients from Gross's supplied implementation.
# Each row is (coefficient for m=1, first chain correction, second correction).
const _A = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const _B = (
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

# A small forward differentiation scalar. The four first derivatives
# correspond to T/T0, rho/rho0, x1, x2. rr is the second derivative
# with respect to rho/rho0. Composition derivatives are unconstrained.
struct _Jet
    v::Float64
    d::NTuple{4,Float64}
    rr::Float64
end

_Jet(v::Real) = _Jet(Float64(v), (0.0, 0.0, 0.0, 0.0), 0.0)

function _seed(v::Float64, k::Int, scale::Float64)
    _Jet(v, ntuple(i -> i == k ? scale : 0.0, 4), 0.0)
end

function _compose(a::_Jet, value::Float64, first::Float64, second::Float64)
    _Jet(value, ntuple(i -> first * a.d[i], 4),
         first * a.rr + second * a.d[2]^2)
end

+(a::_Jet, b::_Jet) =
    _Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4), a.rr + b.rr)
+(a::_Jet, b::Real) = _Jet(a.v + Float64(b), a.d, a.rr)
+(a::Real, b::_Jet) = b + a

-(a::_Jet) = _Jet(-a.v, ntuple(i -> -a.d[i], 4), -a.rr)
-(a::_Jet, b::_Jet) = a + (-b)
-(a::_Jet, b::Real) = a + (-Float64(b))
-(a::Real, b::_Jet) = (-b) + a

function *(a::_Jet, b::_Jet)
    _Jet(a.v * b.v,
         ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4),
         a.rr * b.v + 2.0 * a.d[2] * b.d[2] + a.v * b.rr)
end

function *(a::_Jet, b::Real)
    c = Float64(b)
    _Jet(a.v * c, ntuple(i -> a.d[i] * c, 4), a.rr * c)
end

*(a::Real, b::_Jet) = b * a

function inv(a::_Jet)
    q = inv(a.v)
    _compose(a, q, -q^2, 2.0 * q^3)
end

/(a::_Jet, b::_Jet) = a * inv(b)
/(a::_Jet, b::Real) = a * inv(Float64(b))
/(a::Real, b::_Jet) = Float64(a) * inv(b)

function ^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    _compose(a, a.v^n, n * a.v^(n - 1),
             n * (n - 1) * a.v^(n - 2))
end

function exp(a::_Jet)
    q = exp(a.v)
    _compose(a, q, q, q)
end

function log(a::_Jet)
    q = inv(a.v)
    _compose(a, log(a.v), q, -q^2)
end

function log1p(a::_Jet)
    q = inv(1.0 + a.v)
    _compose(a, log1p(a.v), q, -q^2)
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    masses::Vector{Float64}
    kij::Matrix{Float64}
end

struct _Kernel
    T::Float64
    x::Vector{Float64}
    xj::Vector{_Jet}
    model::_Model
    mbar::_Jet
    diameter::Vector{_Jet}
    moments::NTuple{4,_Jet}
    apar::NTuple{7,_Jet}
    bpar::NTuple{7,_Jet}
    order1::_Jet
    order2::_Jet
end

function _positive(value, name::String)
    value isa Real || throw(ArgumentError("$name must be real"))
    q = Float64(value)
    isfinite(q) && q > 0.0 ||
        throw(DomainError(value, "$name must be finite and positive"))
    q
end

function _vector(values, name::String)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    q = try
        Float64.(values)
    catch
        throw(ArgumentError("$name must contain real numbers"))
    end
    all(isfinite, q) ||
        throw(ArgumentError("$name must contain finite numbers"))
    collect(q)
end

function _prepare(x, m, sigma, epsilon, kij; masses=nothing)
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("parameter vectors must have length $n"))
    all(v -> v > 0.0, mm) ||
        throw(DomainError(mm, "segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(DomainError(ss, "segment diameters must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(DomainError(ee, "energy parameters must be positive"))

    mass = if masses === nothing
        zeros(n)
    else
        q = _vector(masses, "molar_mass_g_mol")
        length(q) == n ||
            throw(DimensionMismatch("molar masses must have length $n"))
        all(v -> v > 0.0, q) ||
            throw(DomainError(q, "molar masses must be positive"))
        q
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be a $n by $n matrix"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = average
            kk[j, i] = average
        end
    end
    _Model(mm, ss, ee, mass, kk), xx
end

function _kernel(T::Float64, x::Vector{Float64}, model::_Model)
    n = length(x)
    tj = _seed(T, 1, T)
    xj = [_seed(x[i], i + 2, 1.0) for i in 1:n]
    diameter = [
        model.sigma[i] *
        (1.0 - 0.12 * exp((-3.0 * model.epsilon[i]) / tj))
        for i in 1:n
    ]
    cs = [_Jet(0.0) for _ in 1:4]
    mb = _Jet(0.0)
    for i in 1:n
        xm = xj[i] * model.m[i]
        mb = mb + xm
        cs[1] = cs[1] + xm
        cs[2] = cs[2] + xm * diameter[i]
        cs[3] = cs[3] + xm * diameter[i]^2
        cs[4] = cs[4] + xm * diameter[i]^3
    end
    moments = ntuple(k -> (pi / 6.0) * cs[k], 4)
    all(c -> isfinite(c.v) && c.v > 0.0, moments) ||
        throw(DomainError(model.sigma,
                          "parameters are outside the Float64 numerical range"))
    f1 = 1.0 - 1.0 / mb
    f2 = f1 * (1.0 - 2.0 / mb)
    apar = ntuple(k -> _A[k][1] + f1 * _A[k][2] + f2 * _A[k][3], 7)
    bpar = ntuple(k -> _B[k][1] + f1 * _B[k][2] + f2 * _B[k][3], 7)

    order1 = _Jet(0.0)
    order2 = _Jet(0.0)
    for i in 1:n, j in 1:n
        sij = 0.5 * model.sigma[i] + 0.5 * model.sigma[j]
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1.0 - model.kij[i, j])
        reduced_energy = eij / tj
        weight = xj[i] * xj[j] * model.m[i] * model.m[j] * sij^3
        order1 = order1 + weight * reduced_energy
        order2 = order2 + weight * reduced_energy^2
    end
    _Kernel(T, copy(x), xj, model, mb, diameter, moments,
            apar, bpar, order1, order2)
end

function _polynomial(coefficients::NTuple{7,_Jet}, eta::_Jet)
    value = coefficients[7]
    for k in 6:-1:1
        value = value * eta + coefficients[k]
    end
    value
end

# All thermodynamic derivatives originate from this one Helmholtz energy.
# rho is molecular number density in angstrom^-3.
function _helmholtz(ctx::_Kernel, rho::_Jet)
    c0, c1, c2, c3 = ctx.moments
    eta = rho * c3
    u = 1.0 - eta

    # Algebraically equivalent to A.6, but nonsingular at zero density.
    q12 = c1 * c2 / (c0 * c3)
    q23 = c2^3 / (c0 * c3^2)
    ahs = 3.0 * q12 * eta / u +
          q23 * eta / u^2 +
          (q23 - 1.0) * log1p(-eta)
    ahc = ctx.mbar * ahs
    for i in eachindex(ctx.x)
        contact = (0.5 * ctx.diameter[i]) * rho * c2
        gminusone = eta / u + 3.0 * contact / u^2 +
                    2.0 * contact^2 / u^3
        ahc = ahc - ctx.xj[i] * (ctx.model.m[i] - 1.0) *
                    log1p(gminusone)
    end

    i1 = _polynomial(ctx.apar, eta)
    i2 = _polynomial(ctx.bpar, eta)
    # Corrected A.11: the complete denominator is inverted.
    c1disp = inv(
        1.0 + ctx.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - ctx.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )
    adisp = -2.0 * pi * rho * i1 * ctx.order1 -
             pi * rho * ctx.mbar * c1disp * i2 * ctx.order2
    ahc + adisp
end

function _sample(ctx::_Kernel, eta::Float64)
    number_density = eta / ctx.moments[4].v
    rhoj = _seed(number_density, 2, number_density)
    a = _helmholtz(ctx, rhoj)
    z = 1.0 + a.d[2]
    derivative = z + a.d[2] + a.rr
    molar_density = number_density / _NUMBER_FACTOR
    scale = R * ctx.T / (_NUMBER_FACTOR * ctx.moments[4].v)
    (
        P=molar_density * R * ctx.T * z,
        Z=z,
        D=derivative,
        dp=scale * derivative,
        a=a,
        rho=molar_density,
        eta=eta
    )
end

function _finite_sample(s)
    isfinite(s.P) && isfinite(s.Z) && isfinite(s.D) &&
    isfinite(s.a.v) && isfinite(s.a.rr) && all(isfinite, s.a.d)
end

function _pressure_tol(ctx::_Kernel, pressure::Float64, eta::Float64)
    scale = R * ctx.T / (_NUMBER_FACTOR * ctx.moments[4].v)
    max(1.0e-10 * pressure, 5.0e-14 * scale * eta)
end

function _extremum(ctx::_Kernel, left::Float64, right::Float64, sign::Float64)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a, b = left, right
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc = sign * _sample(ctx, c).D
    fd = sign * _sample(ctx, d).D
    for _ in 1:48
        if fc < fd
            b = d
            d = c
            fd = fc
            c = b - ratio * (b - a)
            fc = sign * _sample(ctx, c).D
        else
            a = c
            c = d
            fc = fd
            d = a + ratio * (b - a)
            fd = sign * _sample(ctx, d).D
        end
    end
    (a + b) / 2.0
end

function _zero_derivative(ctx::_Kernel, left::Float64, right::Float64,
                          fleft::Float64)
    a, b, fa = left, right, fleft
    for _ in 1:85
        mid = a + 0.5 * (b - a)
        fm = _sample(ctx, mid).D
        if fm == 0.0 || b - a <= 2.0e-13 * max(mid, 1.0e-6)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b = mid
        end
    end
    a + 0.5 * (b - a)
end

# Find spinodals before solving pressure. Refining sampled extrema also
# detects a narrow negative-slope interval close to a critical point.
function _density_bounds(ctx::_Kernel)
    grid = Float64[0.0]
    append!(grid, 10.0 .^ collect(range(-16.0, -2.0; length=49)))
    append!(grid, collect(range(0.01, _ETA_MAX; length=241)))
    sort!(grid)
    unique!(grid)
    slopes = Float64[]
    for eta in grid
        s = _sample(ctx, eta)
        _finite_sample(s) || return nothing
        push!(slopes, s.D)
    end

    nodes = [(grid[i], slopes[i]) for i in eachindex(grid)]
    for i in 2:(length(grid) - 1)
        direction = if slopes[i] < slopes[i - 1] &&
                       slopes[i] <= slopes[i + 1]
            1.0
        elseif slopes[i] > slopes[i - 1] &&
               slopes[i] >= slopes[i + 1]
            -1.0
        else
            0.0
        end
        if direction != 0.0
            eta = _extremum(ctx, grid[i - 1], grid[i + 1], direction)
            slope = _sample(ctx, eta).D
            isfinite(slope) || return nothing
            push!(nodes, (eta, slope))
        end
    end
    sort!(nodes; by=first)

    turning = Float64[]
    for i in 1:(length(nodes) - 1)
        ea, fa = nodes[i]
        eb, fb = nodes[i + 1]
        if fa == 0.0
            push!(turning, ea)
        elseif signbit(fa) != signbit(fb)
            push!(turning, _zero_derivative(ctx, ea, eb, fa))
        end
    end
    bounds = vcat(0.0, turning, _ETA_MAX)
    sort!(bounds)
    unique!(bounds)
    bounds
end

function _pressure_root(ctx::_Kernel, pressure::Float64,
                        left::Float64, right::Float64)
    lo, hi = left, right
    flo = _sample(ctx, lo).P - pressure
    ideal_eta = pressure * _NUMBER_FACTOR * ctx.moments[4].v / (R * ctx.T)
    eta = lo < ideal_eta < hi ? ideal_eta : lo + 0.5 * (hi - lo)

    for _ in 1:140
        s = _sample(ctx, eta)
        _finite_sample(s) || return NaN
        f = s.P - pressure
        abs(f) <= _pressure_tol(ctx, pressure, eta) && return eta
        if signbit(f) == signbit(flo)
            lo, flo = eta, f
        else
            hi = eta
        end
        candidate = eta - f / s.dp
        if !isfinite(candidate) || !(lo < candidate < hi) || candidate == eta
            candidate = lo + 0.5 * (hi - lo)
        end
        candidate == eta && return NaN
        eta = candidate
    end
    NaN
end

function _density_roots(ctx::_Kernel, pressure::Float64, bounds)
    bounds === nothing && return Float64[]
    candidates = Float64[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        sl, sh = _sample(ctx, lo), _sample(ctx, hi)
        _finite_sample(sl) && _finite_sample(sh) || return Float64[]
        fl, fh = sl.P - pressure, sh.P - pressure
        if abs(fl) <= _pressure_tol(ctx, pressure, lo)
            push!(candidates, lo)
        end
        if abs(fh) <= _pressure_tol(ctx, pressure, hi)
            push!(candidates, hi)
        end
        if signbit(fl) != signbit(fh)
            eta = _pressure_root(ctx, pressure, lo, hi)
            isfinite(eta) && push!(candidates, eta)
        end
    end
    sort!(candidates)
    roots = Float64[]
    for eta in candidates
        s = _sample(ctx, eta)
        if eta > 0.0 && s.Z > 0.0 && s.D >= -1.0e-9 &&
           abs(s.P - pressure) <= _pressure_tol(ctx, pressure, eta)
            if isempty(roots) ||
               abs(eta - roots[end]) >
               1.0e-10 * max(abs(eta), abs(roots[end]), 1.0e-16)
                push!(roots, eta)
            end
        end
    end
    roots
end

_gibbs_reduced(s) = s.a.v + (s.Z - 1.0) - log(s.Z)

function _select_state(ctx::_Kernel, pressure::Float64, phase::String, bounds)
    roots = _density_roots(ctx, pressure, bounds)
    isempty(roots) && return nothing
    if phase == "vapor"
        return _sample(ctx, first(roots))
    elseif phase == "liquid"
        return _sample(ctx, last(roots))
    end
    selected = _sample(ctx, first(roots))
    best = _gibbs_reduced(selected)
    for eta in roots[2:end]
        s = _sample(ctx, eta)
        g = _gibbs_reduced(s)
        if g < best
            selected, best = s, g
        end
    end
    selected
end

function _lnphi(ctx::_Kernel, s)
    average = 0.0
    for i in eachindex(ctx.x)
        average += ctx.x[i] * s.a.d[i + 2]
    end
    common = s.a.v + (s.Z - 1.0) - average - log(s.Z)
    [common + s.a.d[i + 2] for i in eachindex(ctx.x)]
end

function _state_failure(n::Int, message::String)
    (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN,
        Gres_J_mol=NaN,
        lnphi=fill(NaN, n),
        converged=false,
        message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. All quantities
are SI except sigma_A, which is in angstrom. Zero density is permitted
and returns the exact ideal-gas limit. This function can evaluate
mechanically unstable densities; `converged` reports numerical success.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(DomainError(rho_mol_m3,
                          "molar density must be finite and nonnegative"))
    model, xx = _prepare(x, m, sigma_A, epsilon_K, kij)
    ctx = _kernel(T, xx, model)
    eta = rho * _NUMBER_FACTOR * ctx.moments[4].v
    isfinite(eta) && 0.0 <= eta <= _ETA_MAX ||
        throw(DomainError(rho_mol_m3,
                          "density exceeds the hard-sphere close-packing limit"))
    s = _sample(ctx, eta)
    good = _finite_sample(s)
    (
        P_Pa=good ? s.P : NaN,
        Z=good ? s.Z : NaN,
        Ares_J_mol=good ? R * T * s.a.v : NaN,
        dP_drho_Pa_m3_mol=good ? R * T * s.D : NaN,
        eta=eta,
        converged=good
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density.
Stable selects the lowest homogeneous Gibbs energy at the specified x.

`Sres_J_mol_K` uses the same-T,density ideal-gas reference of the supplied
public table. `Sres_PT_J_mol_K` uses the same-T,pressure reference of
Gross and Sadowski A.48. Fugacity coefficients use the pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model, xx = _prepare(x, m, sigma_A, epsilon_K, kij;
                         masses=molar_mass_g_mol)
    phase_name = if phase isa AbstractString || phase isa Symbol
        lowercase(String(phase))
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    ctx = _kernel(T, xx, model)
    bounds = _density_bounds(ctx)
    s = _select_state(ctx, P, phase_name, bounds)
    s === nothing &&
        return _state_failure(length(xx),
                              "No converged mechanically stable density root found")
    lnphi = _lnphi(ctx, s)
    all(isfinite, lnphi) ||
        return _state_failure(length(xx), "Nonfinite chemical potential")

    rt = R * T
    entropy_density = R * (-s.a.d[1] - s.a.v)
    entropy_pressure = entropy_density + R * log(s.Z)
    mean_mass = sum(xx[i] * model.masses[i] for i in eachindex(xx))
    (
        rho_mol_m3=s.rho,
        rho_kg_m3=s.rho * mean_mass / 1000.0,
        Z=s.Z,
        Ares_J_mol=rt * s.a.v,
        Hres_J_mol=rt * (-s.a.d[1] + s.Z - 1.0),
        Sres_J_mol_K=entropy_density,
        Sres_PT_J_mol_K=entropy_pressure,
        Gres_J_mol=rt * _gibbs_reduced(s),
        lnphi=lnphi,
        P_calculated_Pa=s.P,
        eta=s.eta,
        converged=true,
        message="converged"
    )
end

function _saturation_residual(ctx::_Kernel, bounds, pressure::Float64)
    roots = _density_roots(ctx, pressure, bounds)
    length(roots) >= 2 || return nothing
    vapor = _sample(ctx, first(roots))
    liquid = _sample(ctx, last(roots))
    liquid.rho > vapor.rho * (1.0 + 1.0e-7) || return nothing
    residual = _gibbs_reduced(liquid) - _gibbs_reduced(vapor)
    isfinite(residual) || return nothing
    (residual=residual, liquid=liquid, vapor=vapor, P=pressure)
end

function _saturation_bracket(ctx::_Kernel, bounds, lower::Float64,
                             upper::Float64, low_result, high_result)
    lo, hi = log(lower), log(upper)
    flo = low_result.residual
    best = abs(flo) < abs(high_result.residual) ? low_result : high_result
    for _ in 1:100
        mid = lo + 0.5 * (hi - lo)
        current = _saturation_residual(ctx, bounds, exp(mid))
        current === nothing && return nothing
        abs(current.residual) < abs(best.residual) && (best = current)
        abs(current.residual) <= 5.0e-9 && return current
        if signbit(current.residual) == signbit(flo)
            lo, flo = mid, current.residual
        else
            hi = mid
        end
        if hi - lo <= 1.0e-11
            return abs(best.residual) <= 1.0e-7 ? best : nothing
        end
    end
    abs(best.residual) <= 1.0e-7 ? best : nothing
end

# Used for pure components and binary compositions with one zero fraction.
function _saturation(ctx::_Kernel, bounds)
    bounds === nothing && return nothing
    length(bounds) >= 4 || return nothing
    pmax = _sample(ctx, bounds[2]).P
    pmin = _sample(ctx, bounds[end - 1]).P
    isfinite(pmax) && isfinite(pmin) && pmax > max(0.0, pmin) ||
        return nothing

    upper = pmax * (1.0 - 1.0e-9)
    lower = if pmin > 0.0
        pmin + max(abs(pmin) * 1.0e-9, pmax * 1.0e-12)
    else
        max(pmax * 1.0e-14, 1.0e-8)
    end
    0.0 < lower < upper || return nothing
    rl = _saturation_residual(ctx, bounds, lower)
    rh = _saturation_residual(ctx, bounds, upper)
    if rl !== nothing && rh !== nothing
        abs(rl.residual) <= 5.0e-9 && return rl
        abs(rh.residual) <= 5.0e-9 && return rh
        if signbit(rl.residual) != signbit(rh.residual)
            return _saturation_bracket(ctx, bounds, lower, upper, rl, rh)
        end
    end

    previous = nothing
    previous_pressure = NaN
    for lp in range(log(lower), log(upper); length=90)
        pressure = exp(lp)
        current = _saturation_residual(ctx, bounds, pressure)
        current === nothing && continue
        abs(current.residual) <= 5.0e-9 && return current
        if previous !== nothing &&
           signbit(previous.residual) != signbit(current.residual)
            return _saturation_bracket(ctx, bounds, previous_pressure, pressure,
                                       previous, current)
        end
        previous = current
        previous_pressure = pressure
    end
    nothing
end

function _vapor_composition(logit::Float64)
    if logit >= 0.0
        q = exp(-logit)
        [1.0 / (1.0 + q), q / (1.0 + q)]
    else
        q = exp(logit)
        [q / (1.0 + q), 1.0 / (1.0 + q)]
    end
end

function _bubble_evaluation(logp::Float64, logit::Float64,
                            liquid_ctx::_Kernel, liquid_bounds)
    abs(logp) <= 650.0 && abs(logit) <= 650.0 || return nothing
    pressure = exp(logp)
    y = _vapor_composition(logit)
    liquid = _select_state(liquid_ctx, pressure, "liquid", liquid_bounds)
    liquid === nothing && return nothing
    vapor_ctx = _kernel(liquid_ctx.T, y, liquid_ctx.model)
    vapor_bounds = _density_bounds(vapor_ctx)
    vapor = _select_state(vapor_ctx, pressure, "vapor", vapor_bounds)
    vapor === nothing && return nothing
    lp_liquid = _lnphi(liquid_ctx, liquid)
    lp_vapor = _lnphi(vapor_ctx, vapor)
    residual = ntuple(i -> log(liquid_ctx.x[i]) + lp_liquid[i] -
                            log(y[i]) - lp_vapor[i], 2)
    all(isfinite, residual) || return nothing
    (
        r=residual,
        P=pressure,
        y=y,
        liquid=liquid,
        vapor=vapor
    )
end

_norm2(r::NTuple{2,Float64}) = max(abs(r[1]), abs(r[2]))

function _bubble_column(logp::Float64, logit::Float64, column::Int,
                        current, liquid_ctx::_Kernel, bounds)
    h = 1.0e-4
    plus = column == 1 ?
        _bubble_evaluation(logp + h, logit, liquid_ctx, bounds) :
        _bubble_evaluation(logp, logit + h, liquid_ctx, bounds)
    minus = column == 1 ?
        _bubble_evaluation(logp - h, logit, liquid_ctx, bounds) :
        _bubble_evaluation(logp, logit - h, liquid_ctx, bounds)
    if plus !== nothing && minus !== nothing
        return ntuple(i -> (plus.r[i] - minus.r[i]) / (2.0 * h), 2)
    elseif plus !== nothing
        return ntuple(i -> (plus.r[i] - current.r[i]) / h, 2)
    elseif minus !== nothing
        return ntuple(i -> (current.r[i] - minus.r[i]) / h, 2)
    end
    nothing
end

function _bubble_linesearch(logp::Float64, logit::Float64, dp::Float64,
                            dy::Float64, current, ctx::_Kernel, bounds)
    norm0 = _norm2(current.r)
    limit = max(1.0, abs(dp) / 2.0, abs(dy) / 3.0)
    dp /= limit
    dy /= limit
    step = 1.0
    for _ in 1:15
        qp = logp + step * dp
        qy = logit + step * dy
        trial = _bubble_evaluation(qp, qy, ctx, bounds)
        if trial !== nothing &&
           _norm2(trial.r) < norm0 * (1.0 - 1.0e-4 * step)
            return (logp=qp, logit=qy, point=trial)
        end
        step *= 0.5
    end
    nothing
end

function _bubble_newton(initial_logp::Float64, initial_logit::Float64,
                        ctx::_Kernel, bounds)
    logp, logit = initial_logp, initial_logit
    current = _bubble_evaluation(logp, logit, ctx, bounds)
    current === nothing && return nothing
    for _ in 1:75
        if _norm2(current.r) <= 5.0e-8
            # A homogeneous fixed point is not a bubble point.
            if current.liquid.rho > current.vapor.rho * (1.0 + 1.0e-5) &&
               current.liquid.D > 0.0 && current.vapor.D > 0.0
                return current
            end
            return nothing
        end

        col1 = _bubble_column(logp, logit, 1, current, ctx, bounds)
        col2 = _bubble_column(logp, logit, 2, current, ctx, bounds)
        col1 === nothing && return nothing
        col2 === nothing && return nothing
        a, c = col1
        b, d = col2
        determinant = a * d - b * c
        next = nothing
        if isfinite(determinant) &&
           abs(determinant) > 1.0e-12 * max(1.0, abs(a * d), abs(b * c))
            dp = (-d * current.r[1] + b * current.r[2]) / determinant
            dy = (c * current.r[1] - a * current.r[2]) / determinant
            if isfinite(dp) && isfinite(dy)
                next = _bubble_linesearch(logp, logit, dp, dy,
                                          current, ctx, bounds)
            end
        end
        if next === nothing
            gp = a * current.r[1] + c * current.r[2]
            gy = b * current.r[1] + d * current.r[2]
            scale = max(abs(gp), abs(gy))
            isfinite(scale) && scale > 0.0 || return nothing
            next = _bubble_linesearch(logp, logit, -0.5 * gp / scale,
                                      -0.5 * gy / scale, current, ctx, bounds)
        end
        next === nothing && return nothing
        logp, logit, current = next.logp, next.logit, next.point
    end
    nothing
end

function _bubble_failure(n::Int, message::String)
    (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message
    )
end

# A corresponding-states estimate is used only to initialize iteration.
# It never supplies a returned thermodynamic value.
function _pressure_guess(ctx::_Kernel, i::Int)
    model = ctx.model
    tc = model.epsilon[i] * (1.0 + 0.45 * model.m[i])
    diameter = model.sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / tc))
    c3 = (pi / 6.0) * model.m[i] * diameter^3
    pc = 0.03 * R * tc / (_NUMBER_FACTOR * c3)
    pc * exp(clamp(5.0 * (1.0 - tc / ctx.T), -80.0, 12.0))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary vapor-liquid equilibrium at specified liquid
composition. Pure fluids and pure endpoints are also supported.
Returns positive pressure, normalized vapor composition and both molar
densities on success. Nonexistence or numerical failure returns NaNs
and `converged=false`; homogeneous fixed points are rejected.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model, xx = _prepare(x_liquid, m, sigma_A, epsilon_K, kij;
                         masses=molar_mass_g_mol)
    n = length(xx)
    ctx = _kernel(T, xx, model)
    bounds = _density_bounds(ctx)
    bounds === nothing &&
        return _bubble_failure(n, "Nonfinite equation-of-state evaluation")

    if n == 1 || count(v -> v > 0.0, xx) == 1
        sat = _saturation(ctx, bounds)
        sat === nothing &&
            return _bubble_failure(n, "No separated pure-fluid saturation found")
        return (
            P_Pa=sat.P,
            y_vapor=copy(xx),
            rho_liquid_mol_m3=sat.liquid.rho,
            rho_vapor_mol_m3=sat.vapor.rho,
            converged=true,
            message="converged"
        )
    end

    estimates = Float64[]
    for i in 1:2
        xpure = zeros(2)
        xpure[i] = 1.0
        pure_ctx = _kernel(T, xpure, model)
        pure_bounds = _density_bounds(pure_ctx)
        sat = _saturation(pure_ctx, pure_bounds)
        estimate = sat === nothing ? _pressure_guess(ctx, i) : sat.P
        isfinite(estimate) && estimate > 0.0 ||
            return _bubble_failure(n, "Unable to construct finite initial estimates")
        push!(estimates, estimate)
    end

    estimated_pressure = xx[1] * estimates[1] + xx[2] * estimates[2]
    scale = R * T / (_NUMBER_FACTOR * ctx.moments[4].v)
    isfinite(estimated_pressure) && estimated_pressure > 0.0 ||
        return _bubble_failure(n, "Nonfinite initial pressure")
    estimated_logit = clamp(log(xx[1]) + log(estimates[1]) -
                            log(xx[2]) - log(estimates[2]), -650.0, 650.0)

    starts = Tuple{Float64,Float64}[]
    pressures = [
        estimated_pressure,
        0.3 * estimated_pressure,
        3.0 * estimated_pressure,
        0.1 * estimated_pressure,
        10.0 * estimated_pressure,
        0.001 * scale,
        0.01 * scale,
        0.05 * scale,
        0.2 * scale
    ]
    for pressure in pressures
        if isfinite(pressure) && pressure > 0.0
            push!(starts, (log(pressure), estimated_logit))
        end
    end
    for initial_y in (0.1, 0.9, 0.5)
        push!(starts, (log(estimated_pressure),
                       log(initial_y) - log1p(-initial_y)))
    end

    for (initial_pressure, initial_y) in starts
        result = _bubble_newton(initial_pressure, initial_y, ctx, bounds)
        if result !== nothing
            return (
                P_Pa=result.P,
                y_vapor=result.y ./ sum(result.y),
                rho_liquid_mol_m3=result.liquid.rho,
                rho_vapor_mol_m3=result.vapor.rho,
                fugacity_log_residual=collect(result.r),
                converged=true,
                message="converged"
            )
        end
    end
    _bubble_failure(n,
                    "No separated bubble solution found within the iteration budget")
end

end