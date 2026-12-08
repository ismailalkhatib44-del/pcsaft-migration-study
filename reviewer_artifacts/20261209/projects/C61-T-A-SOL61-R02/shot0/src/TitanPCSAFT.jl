module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0))

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

# First directional derivatives. This local scalar arithmetic differentiates the
# same Helmholtz expression used for pressure, composition and temperature.
# No finite differences enter the thermodynamic property calculations.
struct First <: Number
    value::Float64
    derivative::Float64
end

First(v::Real, d::Real) = First(Float64(v), Float64(d))
Base.zero(::First) = First(0.0, 0.0)
Base.one(::First) = First(1.0, 0.0)

Base.:+(a::First, b::First) =
    First(a.value + b.value, a.derivative + b.derivative)
Base.:+(a::First, b::Real) = First(a.value + b, a.derivative)
Base.:+(a::Real, b::First) = b + a
Base.:-(a::First) = First(-a.value, -a.derivative)
Base.:-(a::First, b::First) =
    First(a.value - b.value, a.derivative - b.derivative)
Base.:-(a::First, b::Real) = First(a.value - b, a.derivative)
Base.:-(a::Real, b::First) = First(a - b.value, -b.derivative)
Base.:*(a::First, b::First) =
    First(a.value * b.value,
          a.derivative * b.value + a.value * b.derivative)
Base.:*(a::First, b::Real) = First(a.value * b, a.derivative * b)
Base.:*(a::Real, b::First) = b * a
Base.:/(a::First, b::First) =
    First(a.value / b.value,
          (a.derivative - (a.value / b.value) * b.derivative) / b.value)
Base.:/(a::First, b::Real) = First(a.value / b, a.derivative / b)
Base.:/(a::Real, b::First) =
    First(a / b.value, -(a / b.value) * b.derivative / b.value)

function Base.:^(a::First, n::Integer)
    n == 0 && return First(1.0, 0.0)
    First(a.value^n, n * a.value^(n - 1) * a.derivative)
end

function Base.exp(a::First)
    v = exp(a.value)
    First(v, v * a.derivative)
end

Base.log(a::First) = First(log(a.value), a.derivative / a.value)
Base.log1p(a::First) =
    First(log1p(a.value), a.derivative / (1.0 + a.value))

# Columns are the three chain-length coefficient families; rows are powers 0:6.
# Gross and Sadowski (2001), Table 1.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const B_COEFF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

struct Model
    m::Vector{Float64}
    sigma_A::Vector{Float64}
    epsilon_K::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    result = [Float64(z) for z in v]
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite real numbers"))
    result
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    result = Float64(v)
    isfinite(result) && result > 0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    result
end

function _model(m, sigma_A, epsilon_K, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component parameter vector lengths differ"))
    all(z -> z > 0, mm) &&
        all(z -> z > 0, ss) &&
        all(z -> z > 0, ee) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-10) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    Model(mm, ss, ee, kk)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n ||
        throw(DimensionMismatch("composition and parameter lengths differ"))
    all(z -> z >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    isfinite(total) && abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    # Only remove floating-point normalization error; arbitrary weights are rejected.
    xx ./ total
end

function _masses(molar_mass_g_mol, n)
    masses = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == n ||
        throw(DimensionMismatch("molar mass and parameter lengths differ"))
    all(z -> z > 0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    masses .* 1.0e-3
end

# This routine deliberately permits independent composition derivatives without
# renormalizing the seeded composition, as required by Appendix A.33.
function _prepare(T, x, model::Model)
    n = length(model.m)
    d = [model.sigma_A[i] *
         (1 - 0.12 * exp(-3 * model.epsilon_K[i] / T)) for i in 1:n]
    initial = zero(T + x[1])
    s0 = initial
    s1 = initial
    s2 = initial
    s3 = initial
    for i in 1:n
        weight = x[i] * model.m[i]
        s0 += weight
        s1 += weight * d[i]
        s2 += weight * d[i]^2
        s3 += weight * d[i]^3
    end
    u = (s0 - 1) / s0
    v = u * (s0 - 2) / s0
    ac = [row[1] + u * row[2] + v * row[3] for row in A_COEFF]
    bc = [row[1] + u * row[2] + v * row[3] for row in B_COEFF]
    mix1 = initial
    mix2 = initial
    for i in 1:n, j in 1:n
        sij = (model.sigma_A[i] + model.sigma_A[j]) / 2
        eij = sqrt(model.epsilon_K[i] * model.epsilon_K[j]) *
              (1 - model.kij[i, j]) / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        mix1 += weight * eij
        mix2 += weight * eij^2
    end
    chainweights = [x[i] * (model.m[i] - 1) for i in 1:n]
    (d=d, s0=s0, s1=s1, s2=s2, s3=s3, ac=ac, bc=bc,
     mix1=mix1, mix2=mix2, chainweights=chainweights)
end

function _polynomial(coeff, eta)
    result = coeff[7]
    for i in 6:-1:1
        result = result * eta + coeff[i]
    end
    result
end

# Dimensionless residual Helmholtz energy per molecule, equivalently Ares/(RT).
# Rewriting A.6 in terms of moments cancels density factors algebraically.
# The expression therefore also has a regular, exact vacuum limit.
function _energy(rho_mol_m3, prep)
    number_density = rho_mol_m3 * NUMBER_DENSITY_FACTOR
    c = (pi / 6) * number_density
    eta = c * prep.s3
    q = 1 - eta
    ahs = 3 * c * prep.s1 * prep.s2 / (prep.s0 * q) +
          c * prep.s2^3 / (prep.s0 * prep.s3 * q^2) +
          (prep.s2^3 / (prep.s0 * prep.s3^2) - 1) * log1p(-eta)
    ahc = prep.s0 * ahs
    zeta2 = c * prep.s2
    for i in eachindex(prep.d)
        halfd = prep.d[i] / 2
        gii = 1 / q + halfd * 3 * zeta2 / q^2 +
              halfd^2 * 2 * zeta2^2 / q^3
        ahc -= prep.chainweights[i] * log(gii)
    end
    c1 = 1 / (
        1 + prep.s0 * (8 * eta - 2 * eta^2) / q^4 +
        (1 - prep.s0) *
        (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (q^2 * (2 - eta)^2)
    )
    i1 = _polynomial(prep.ac, eta)
    i2 = _polynomial(prep.bc, eta)
    adisp = -2 * pi * number_density * i1 * prep.mix1 -
            pi * number_density * prep.s0 * c1 * i2 * prep.mix2
    ahc + adisp
end

_eta_factor(prep) = (pi / 6) * NUMBER_DENSITY_FACTOR * prep.s3

function _point(T::Float64, rho::Float64, prep)
    result = _energy(First(rho, rho), prep)
    z = 1 + result.derivative
    p = rho * R * T * z
    (a=result.value, Z=z, P=p)
end

function _p_eta(eta::Float64, T::Float64, prep)
    _point(T, eta / _eta_factor(prep), prep).P
end

function _check_density(rho::Float64, prep)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    eta = rho * _eta_factor(prep)
    0 <= eta < ETA_MAX ||
        throw(ArgumentError("density must give a packing fraction below $ETA_MAX"))
end

function _chemical(T, rho, x, model, prep, point)
    n = length(x)
    if n == 1
        return [point.a + point.Z - 1]
    end
    derivatives = zeros(n)
    for k in 1:n
        seeded = [First(x[j], j == k ? 1.0 : 0.0) for j in 1:n]
        derivatives[k] = _energy(rho, _prepare(T, seeded, model)).derivative
    end
    projection = sum(x .* derivatives)
    [point.a + point.Z - 1 + derivatives[k] - projection for k in 1:n]
end

function _lnphi(T, rho, x, model, prep)
    point = _point(T, rho, prep)
    point.Z > 0 && isfinite(point.Z) ||
        throw(ConvergenceError("fugacity requires positive finite Z"))
    mu = _chemical(T, rho, x, model, prep, point)
    values = mu .- log(point.Z)
    all(isfinite, values) ||
        throw(ConvergenceError("nonfinite fugacity coefficients"))
    (lnphi=values, point=point)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at an explicit molar density. Returns pressure in Pa,
total Z (including the ideal contribution), residual Helmholtz energy in J/mol,
and `converged`. Zero density is supported. Negative pressure at an admissible
density is a possible EOS result and does not imply phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    rho = Float64(rho_mol_m3)
    prep = _prepare(T, xx, model)
    _check_density(rho, prep)
    point = _point(T, rho, prep)
    all(isfinite, (point.P, point.Z, point.a)) ||
        throw(ConvergenceError("nonfinite fixed-density EOS result"))
    (P_Pa=point.P, Z=point.Z, Ares_J_mol=R * T * point.a,
     eta=rho * _eta_factor(prep), converged=true)
end

# Root enumeration uses both a logarithmic dilute grid and a dense packing grid.
# The ideal-density points retain resolution even at extremely small pressures.
function _density_grid(T, P, prep)
    ideal_eta = P / (R * T) * _eta_factor(prep)
    grid = Float64[0.0]
    append!(grid, exp.(range(log(1.0e-14), stop=log(0.01), length=100)))
    append!(grid, collect(range(0.01, stop=ETA_MAX * (1 - 1.0e-10),
                                length=513)))
    for multiplier in (0.01, 0.1, 0.5, 1.0, 2.0, 10.0)
        value = ideal_eta * multiplier
        if isfinite(value) && 0 < value < ETA_MAX
            push!(grid, value)
        end
    end
    sort!(grid)
    unique!(grid)
    grid
end

function _bisect_pressure(T, P, prep, lo, hi, flo, fhi)
    best = abs(flo) < abs(fhi) ? lo : hi
    bestres = min(abs(flo), abs(fhi))
    for iteration in 1:140
        mid = lo + (hi - lo) / 2
        fmid = _p_eta(mid, T, prep) - P
        isfinite(fmid) ||
            throw(ConvergenceError("nonfinite pressure during density solve"))
        if abs(fmid) < bestres
            best = mid
            bestres = abs(fmid)
        end
        abs(fmid) <= 1.0e-11 * max(P, 1.0) && return mid
        if signbit(fmid) == signbit(flo)
            lo = mid
            flo = fmid
        else
            hi = mid
            fhi = fmid
        end
        if hi - lo <= 8 * eps(Float64) * max(abs(mid), floatmin(Float64))
            return best
        end
    end
    best
end

function _density_roots(T::Float64, P::Float64, prep)
    grid = _density_grid(T, P, prep)
    eta_roots = Float64[]
    lo = grid[1]
    flo = -P
    for index in 2:length(grid)
        hi = grid[index]
        fhi = _p_eta(hi, T, prep) - P
        if !isfinite(fhi)
            throw(ConvergenceError("nonfinite pressure while enumerating roots"))
        end
        if fhi == 0
            push!(eta_roots, hi)
        elseif flo != 0 && signbit(flo) != signbit(fhi)
            push!(eta_roots, _bisect_pressure(T, P, prep, lo, hi, flo, fhi))
        end
        lo = hi
        flo = fhi
    end

    roots = Float64[]
    for eta in eta_roots
        eta > 0 || continue
        h = eta * 1.0e-5
        lower = max(0.0, eta - h)
        upper = min(ETA_MAX * (1 - 1.0e-12), eta + h)
        slope = (_p_eta(upper, T, prep) - _p_eta(lower, T, prep)) /
                (upper - lower)
        residual = abs(_p_eta(eta, T, prep) - P)
        if isfinite(slope) && slope > 0 &&
           residual <= 1.0e-7 * max(P, 1.0)
            rho = eta / _eta_factor(prep)
            if isempty(roots) || abs(rho - roots[end]) >
                                 1.0e-7 * max(rho, roots[end])
                push!(roots, rho)
            end
        end
    end
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root was found"))
    roots
end

function _report_state(T, P, rho, x, masses, model, prep, phase, roots)
    fugacity = _lnphi(T, rho, x, model, prep)
    point = fugacity.point
    aT = _energy(rho, _prepare(First(T, 1.0), x, model)).derivative
    hRT = -T * aT + point.Z - 1
    # The supplied public entropy column uses the equal-density ideal reference.
    sR = -T * aT - point.a
    phi = exp.(fugacity.lnphi)
    all(isfinite, phi) && all(z -> z > 0, phi) ||
        throw(ConvergenceError("fugacity coefficients overflowed or underflowed"))
    all(isfinite, (aT, hRT, sR)) ||
        throw(ConvergenceError("nonfinite caloric properties"))
    (rho_mol_m3=rho,
     rho_mass_kg_m3=rho * sum(x .* masses),
     Z=point.Z,
     Ares_J_mol=R * T * point.a,
     Hres_J_mol=R * T * hRT,
     Sres_J_mol_K=R * sR,
     Sres_PT_J_mol_K=R * (sR + log(point.Z)),
     Gres_J_mol=R * T * (point.a + point.Z - 1 - log(point.Z)),
     lnphi=fugacity.lnphi,
     phi=phi,
     mu_res_RT=_chemical(T, rho, x, model, prep, point),
     eta=rho * _eta_factor(prep),
     pressure_residual=abs(point.P / P - 1),
     density_roots_mol_m3=copy(roots),
     phase=phase,
     converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor selects the lowest mechanically stable density root; liquid selects the
highest. Stable selects the lowest residual Gibbs energy at the specified
composition. This is homogeneous root selection, not a mixture flash.

`Sres_J_mol_K` uses the equal-temperature, equal-density ideal reference of the
supplied public table. `Sres_PT_J_mol_K` additionally supplies the equal-pressure
entropy departure from Gross and Sadowski A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    masses = _masses(molar_mass_g_mol, length(model.m))
    phase_name = phase isa Symbol ? String(phase) :
                 phase isa AbstractString ? String(phase) : ""
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    prep = _prepare(T, xx, model)
    roots = _density_roots(T, P, prep)
    if phase_name == "vapor"
        rho = first(roots)
    elseif phase_name == "liquid"
        rho = last(roots)
    else
        gibbs = [begin
            point = _point(T, density, prep)
            point.a + point.Z - 1 - log(point.Z)
        end for density in roots]
        rho = roots[argmin(gibbs)]
    end
    _report_state(T, P, rho, xx, masses, model, prep, phase_name, roots)
end

_norm(r) = max(abs(r[1]), abs(r[2]))

function _logistic(v)
    if v >= 0
        1 / (1 + exp(-v))
    else
        e = exp(v)
        e / (1 + e)
    end
end

_logit(y) = log(y) - log1p(-y)

function _bubble_equations(T, x, model, liquid_prep, u, v)
    isfinite(u) && isfinite(v) && abs(v) < 32 ||
        throw(ConvergenceError("bubble iteration left its admissible domain"))
    P = exp(u)
    isfinite(P) && P > 0 ||
        throw(ConvergenceError("invalid trial bubble pressure"))
    y1 = _logistic(v)
    y = [y1, 1 - y1]
    vapor_prep = _prepare(T, y, model)
    liquid_roots = _density_roots(T, P, liquid_prep)
    vapor_roots = _density_roots(T, P, vapor_prep)
    rhol = last(liquid_roots)
    rhov = first(vapor_roots)
    # Exclude the homogeneous x=y, rho_l=rho_v solution.
    rhol > rhov * 1.001 ||
        throw(ConvergenceError("trial phases are not distinct"))
    fl = _lnphi(T, rhol, x, model, liquid_prep)
    fv = _lnphi(T, rhov, y, model, vapor_prep)
    residual = (
        log(x[1]) + fl.lnphi[1] - log(y[1]) - fv.lnphi[1],
        log(x[2]) + fl.lnphi[2] - log(y[2]) - fv.lnphi[2]
    )
    all(isfinite, residual) ||
        throw(ConvergenceError("nonfinite bubble residual"))
    (r=residual, P=P, y=y, rhol=rhol, rhov=rhov,
     pressure_residual=max(abs(fl.point.P / P - 1),
                           abs(fv.point.P / P - 1)))
end

function _try_bubble(T, x, model, prep, u, v)
    try
        _bubble_equations(T, x, model, prep, u, v)
    catch err
        if err isa ConvergenceError || err isa DomainError
            return nothing
        end
        rethrow()
    end
end

function _bubble_jacobian_column(T, x, model, prep, u, v, base, column)
    h = 2.0e-4
    up = column == 1 ? u + h : u
    um = column == 1 ? u - h : u
    vp = column == 2 ? v + h : v
    vm = column == 2 ? v - h : v
    plus = _try_bubble(T, x, model, prep, up, vp)
    minus = _try_bubble(T, x, model, prep, um, vm)
    if plus !== nothing && minus !== nothing
        return ((plus.r[1] - minus.r[1]) / (2 * h),
                (plus.r[2] - minus.r[2]) / (2 * h))
    elseif plus !== nothing
        return ((plus.r[1] - base.r[1]) / h,
                (plus.r[2] - base.r[2]) / h)
    elseif minus !== nothing
        return ((base.r[1] - minus.r[1]) / h,
                (base.r[2] - minus.r[2]) / h)
    end
    nothing
end

function _bubble_newton(T, x, model, prep, initial_u, initial_v)
    u = initial_u
    v = initial_v
    base = _try_bubble(T, x, model, prep, u, v)
    base === nothing && return nothing

    for iteration in 1:70
        oldnorm = _norm(base.r)
        if oldnorm < 2.0e-9 && base.pressure_residual < 1.0e-7
            return (point=base, iterations=iteration)
        end
        j1 = _bubble_jacobian_column(T, x, model, prep, u, v, base, 1)
        j2 = _bubble_jacobian_column(T, x, model, prep, u, v, base, 2)
        (j1 === nothing || j2 === nothing) && return nothing
        determinant = j1[1] * j2[2] - j2[1] * j1[2]
        isfinite(determinant) && abs(determinant) > 1.0e-14 ||
            return nothing
        r1, r2 = base.r
        du = (-r1 * j2[2] + j2[1] * r2) / determinant
        dv = (j1[2] * r1 - j1[1] * r2) / determinant
        isfinite(du) && isfinite(dv) || return nothing
        scale = max(1.0, abs(du), abs(dv) / 2)
        du /= scale
        dv /= scale

        accepted = false
        step = 1.0
        for backtrack in 1:18
            trial = _try_bubble(T, x, model, prep, u + step * du, v + step * dv)
            if trial !== nothing &&
               _norm(trial.r) < oldnorm * (1 - 1.0e-4 * step)
                u += step * du
                v += step * dv
                base = trial
                accepted = true
                break
            end
            step /= 2
        end

        # A descent direction can help when the Newton direction hits a branch edge.
        if !accepted
            du = -(j1[1] * r1 + j1[2] * r2)
            dv = -(j2[1] * r1 + j2[2] * r2)
            scale = max(abs(du), abs(dv), 1.0e-30)
            du = 0.2 * du / scale
            dv = 0.2 * dv / scale
            step = 1.0
            for backtrack in 1:18
                trial = _try_bubble(T, x, model, prep,
                                    u + step * du, v + step * dv)
                if trial !== nothing && _norm(trial.r) < oldnorm
                    u += step * du
                    v += step * dv
                    base = trial
                    accepted = true
                    break
                end
                step /= 2
            end
        end
        accepted || return nothing
    end
    nothing
end

# Parameter-based corresponding-state estimates are initial guesses only.
# Every reported equilibrium is subsequently solved with the full PC-SAFT EOS.
function _bubble_guess(T, x, model)
    estimates = zeros(length(x))
    for i in eachindex(x)
        m = model.m[i]
        reduced_tc = 1.275 + 0.75 * (m - 1) / (1 + 0.4 * (m - 1))
        tc = model.epsilon_K[i] * reduced_tc
        dc = model.sigma_A[i] *
             (1 - 0.12 * exp(-3 * model.epsilon_K[i] / tc))
        critical_density = 0.16 / ((pi / 6) * NUMBER_DENSITY_FACTOR * m * dc^3)
        pc = 0.28 * R * tc * critical_density
        omega = max(-0.1, 0.011 + 0.13 * (m - 1))
        exponent = clamp(5.37 * (1 + omega) * (1 - tc / T), -40.0, 40.0)
        estimates[i] = pc * exp(exponent)
    end
    weighted = x .* estimates
    P = sum(weighted)
    isfinite(P) && P > 0 ||
        throw(ConvergenceError("could not construct a finite bubble starting guess"))
    P, clamp(weighted[1] / P, 1.0e-9, 1 - 1.0e-9)
end

function _bubble_result(solution)
    point = solution.point
    (P_Pa=point.P,
     y_vapor=copy(point.y),
     rho_liquid_mol_m3=point.rhol,
     rho_vapor_mol_m3=point.rhov,
     fugacity_residual=_norm(point.r),
     pressure_residual=point.pressure_residual,
     iterations=solution.iterations,
     converged=true)
end

# Pure-component endpoint support: identify the subcritical pressure window,
# then bracket the equality of the liquid and vapor Gibbs energies.
function _extremum_pressure(T, prep, lo, hi, maximize)
    ratio = (sqrt(5.0) - 1) / 2
    c = hi - ratio * (hi - lo)
    d = lo + ratio * (hi - lo)
    fc = _p_eta(c, T, prep)
    fd = _p_eta(d, T, prep)
    for iteration in 1:90
        keep_left = maximize ? fc > fd : fc < fd
        if keep_left
            hi = d
            d = c
            fd = fc
            c = hi - ratio * (hi - lo)
            fc = _p_eta(c, T, prep)
        else
            lo = c
            c = d
            fc = fd
            d = lo + ratio * (hi - lo)
            fd = _p_eta(d, T, prep)
        end
    end
    _p_eta((lo + hi) / 2, T, prep)
end

function _coexistence_window(T, prep)
    grid = collect(range(1.0e-8, stop=ETA_MAX * (1 - 1.0e-8), length=801))
    pressures = [_p_eta(eta, T, prep) for eta in grid]
    maximum_index = 0
    minimum_index = 0
    for i in 2:(length(grid) - 1)
        if maximum_index == 0 &&
           pressures[i] > pressures[i - 1] && pressures[i] > pressures[i + 1]
            maximum_index = i
        elseif maximum_index != 0 &&
               pressures[i] < pressures[i - 1] && pressures[i] < pressures[i + 1]
            minimum_index = i
            break
        end
    end
    if maximum_index == 0 || minimum_index == 0
        throw(ConvergenceError("no subcritical two-phase pressure window exists"))
    end
    imax = maximum_index
    imin = minimum_index
    pmax = _extremum_pressure(T, prep, grid[imax - 1], grid[imax + 1], true)
    pmin = _extremum_pressure(T, prep, grid[imin - 1], grid[imin + 1], false)
    pmax > max(pmin, 0.0) ||
        throw(ConvergenceError("no positive saturation-pressure window exists"))
    lower = max(pmax * 1.0e-10, pmin + abs(pmin) * 1.0e-7, 1.0e-10)
    upper = pmax * (1 - 1.0e-7)
    lower < upper ||
        throw(ConvergenceError("saturation-pressure window is unresolved"))
    lower, upper
end

function _pure_equations(T, P, prep, x)
    roots = _density_roots(T, P, prep)
    length(roots) >= 2 ||
        throw(ConvergenceError("saturation requires distinct liquid and vapor roots"))
    rhol = last(roots)
    rhov = first(roots)
    rhol > 1.001 * rhov ||
        throw(ConvergenceError("saturation phases are not distinct"))
    pl = _point(T, rhol, prep)
    pv = _point(T, rhov, prep)
    delta = (pl.a + pl.Z - 1 - log(pl.Z)) -
            (pv.a + pv.Z - 1 - log(pv.Z))
    (r=(delta, delta), P=P, y=copy(x), rhol=rhol, rhov=rhov,
     pressure_residual=max(abs(pl.P / P - 1), abs(pv.P / P - 1)))
end

function _try_pure(T, P, prep, x)
    try
        _pure_equations(T, P, prep, x)
    catch err
        if err isa ConvergenceError || err isa DomainError
            return nothing
        end
        rethrow()
    end
end

function _pure_bubble(T, x, prep)
    lower, upper = _coexistence_window(T, prep)
    grid = vcat(
        exp.(range(log(lower), stop=log(upper), length=100)),
        collect(range(lower, stop=upper, length=100))
    )
    sort!(grid)
    unique!(grid)
    previous = nothing
    for P in grid
        current = _try_pure(T, P, prep, x)
        current === nothing && continue
        if abs(current.r[1]) < 2.0e-9
            return _bubble_result((point=current, iterations=0))
        end
        if previous !== nothing &&
           signbit(previous.r[1]) != signbit(current.r[1])
            lo = log(previous.P)
            hi = log(current.P)
            flo = previous.r[1]
            for iteration in 1:100
                u = (lo + hi) / 2
                middle = _pure_equations(T, exp(u), prep, x)
                if abs(middle.r[1]) < 2.0e-9
                    return _bubble_result((point=middle, iterations=iteration))
                end
                if signbit(middle.r[1]) == signbit(flo)
                    lo = u
                    flo = middle.r[1]
                else
                    hi = u
                end
            end
            throw(ConvergenceError("saturation pressure did not converge"))
        end
        previous = current
    end
    throw(ConvergenceError("could not bracket saturation pressure"))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point from equality of both component
fugacities and equality of pressure. Pressure and vapor composition remain
positive through logarithmic/logit iteration. A converged result always has
distinct positive phase densities. Pure endpoints are supported when a
subcritical saturation state exists; absence of an equilibrium raises
`ConvergenceError`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    x = _composition(x_liquid, length(model.m))
    _masses(molar_mass_g_mol, length(model.m))
    prep = _prepare(T, x, model)
    if length(x) == 1 || any(z -> z == 0, x)
        return _pure_bubble(T, x, prep)
    end

    pressure_guess, yguess = _bubble_guess(T, x, model)
    guesses = Tuple{Float64, Float64}[]
    for multiplier in (1.0, 0.6, 1.5, 0.25, 2.5, 0.1, 5.0)
        push!(guesses, (log(pressure_guess * multiplier), _logit(yguess)))
    end
    for yy in ((x[1] + yguess) / 2, 0.98, 0.90, 0.10, 0.02, x[1])
        for multiplier in (1.0, 0.5, 2.0)
            push!(guesses, (log(pressure_guess * multiplier),
                           _logit(clamp(yy, 1.0e-9, 1 - 1.0e-9))))
        end
    end

    for (u, v) in guesses
        solution = _bubble_newton(T, x, model, prep, u, v)
        solution !== nothing && return _bubble_result(solution)
    end
    throw(ConvergenceError(
        "binary bubble calculation did not find a distinct two-phase equilibrium"
    ))
end

end