module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-9

# Gross and Sadowski (2001), Table 1; indices correspond to powers 0:6.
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

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# A scalar forward derivative. It is internal and needs no AD dependency.
struct _Dual <: Number
    v::Float64
    d::Float64
end
Base.zero(::Type{_Dual}) = _Dual(0.0, 0.0)
Base.zero(::_Dual) = zero(_Dual)
Base.one(::Type{_Dual}) = _Dual(1.0, 0.0)
Base.one(::_Dual) = one(_Dual)
Base.:+(a::_Dual, b::_Dual) = _Dual(a.v + b.v, a.d + b.d)
Base.:+(a::_Dual, b::Real) = _Dual(a.v + Float64(b), a.d)
Base.:+(a::Real, b::_Dual) = b + a
Base.:-(a::_Dual) = _Dual(-a.v, -a.d)
Base.:-(a::_Dual, b::_Dual) = _Dual(a.v - b.v, a.d - b.d)
Base.:-(a::_Dual, b::Real) = _Dual(a.v - Float64(b), a.d)
Base.:-(a::Real, b::_Dual) = _Dual(Float64(a) - b.v, -b.d)
Base.:*(a::_Dual, b::_Dual) = _Dual(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_Dual, b::Real) = _Dual(a.v * Float64(b), a.d * Float64(b))
Base.:*(a::Real, b::_Dual) = b * a
Base.:/(a::_Dual, b::_Dual) =
    _Dual(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::_Dual, b::Real) = _Dual(a.v / Float64(b), a.d / Float64(b))
Base.:/(a::Real, b::_Dual) = _Dual(Float64(a), 0.0) / b
function Base.:^(a::_Dual, n::Integer)
    n == 0 && return one(_Dual)
    _Dual(a.v^n, n * a.v^(n - 1) * a.d)
end
Base.exp(a::_Dual) = _Dual(exp(a.v), exp(a.v) * a.d)
Base.log(a::_Dual) = _Dual(log(a.v), a.d / a.v)
Base.log1p(a::_Dual) = _Dual(log1p(a.v), a.d / (1.0 + a.v))

struct _Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$label must be finite"))
    w
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    w = Float64(v)
    isfinite(w) && w > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    w
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter dimensions must match x"))
    all(z -> z > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(z -> z > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(z -> z >= 0.0, ee) ||
        throw(ArgumentError("segment energies must be nonnegative"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(z -> z isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    xx, _Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    mw = _vector(mass, "molar_mass_g_mol")
    length(mw) == n || throw(ArgumentError("molar mass dimensions must match x"))
    all(z -> z > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive"))
    mw
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph
end

# Context can contain Float64 or _Dual values. Composition differentiation
# deliberately does not impose sum(x)=1 inside this function.
function _context(T, x, p::_Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    a = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    b = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    w1 = 0.0
    w2 = 0.0
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j])
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        w1 = w1 + weight * (eij / T)
        w2 = w2 + weight * (eij / T)^2
    end
    (x=x, m=p.m, d=d, s0=s0, s1=s1, s2=s2, s3=s3,
     a=a, b=b, w1=w1, w2=w2,
     ratio12=s1 * s2 / (s0 * s3),
     ratio222=s2^3 / (s0 * s3^2))
end

function _poly(a, e)
    result = a[7]
    for i in 6:-1:1
        result = result * e + a[i]
    end
    result
end

# d(eta * I)/deta, evaluated without negative powers of eta.
function _weighted_poly(a, e)
    result = 7.0 * a[7]
    for i in 6:-1:1
        result = result * e + i * a[i]
    end
    result
end

# A.4, A.6, A.7, A.10 and A.24-A.31.
function _eos(eta, c)
    q = 1.0 - eta
    z2 = eta * c.s2 / c.s3
    number_density = eta / ((pi / 6.0) * c.s3)

    # This rearrangement of A.6 removes divisions by density and supplies
    # a regular ideal-gas limit, including for derivative evaluations.
    ahs = 3.0 * c.ratio12 * eta / q +
          c.ratio222 * eta / q^2 +
          (c.ratio222 - 1.0) * log1p(-eta)
    zhs = eta / q +
          3.0 * c.ratio12 * eta / q^2 +
          c.ratio222 * eta^2 * (3.0 - eta) / q^3
    ahc = c.s0 * ahs
    zhc = c.s0 * zhs
    for i in eachindex(c.x)
        halfd = c.d[i] / 2.0
        gm1 = eta / q + halfd * 3.0 * z2 / q^2 +
              halfd^2 * 2.0 * z2^2 / q^3
        rhodg = eta / q^2 +
                halfd * (3.0 * z2 / q^2 + 6.0 * z2 * eta / q^3) +
                halfd^2 * (4.0 * z2^2 / q^3 +
                           6.0 * z2^2 * eta / q^4)
        chain = c.x[i] * (c.m[i] - 1.0)
        ahc = ahc - chain * log1p(gm1)
        zhc = zhc - chain * rhodg / (1.0 + gm1)
    end

    c1 = 1.0 / (1.0 +
        c.s0 * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - c.s0) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q^2 * (2.0 - eta)^2))
    c2 = -c1^2 * (
        c.s0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - c.s0) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q^3 * (2.0 - eta)^3))
    i1 = _poly(c.a, eta)
    i2 = _poly(c.b, eta)
    adisp = -2.0 * pi * number_density * i1 * c.w1 -
            pi * number_density * c.s0 * c1 * i2 * c.w2
    zdisp = -2.0 * pi * number_density * _weighted_poly(c.a, eta) * c.w1 -
            pi * number_density * c.s0 *
            (c1 * _weighted_poly(c.b, eta) + c2 * eta * i2) * c.w2
    (a=ahc + adisp, Z=1.0 + zhc + zdisp)
end

function _helmholtz(T, number_density, x, p)
    c = _context(T, x, p)
    _eos((pi / 6.0) * number_density * c.s3, c).a
end

function _chemical_potential(T, rho, x, p, a, Z)
    number_density = rho * NUMBER_DENSITY_FACTOR
    gradient = zeros(length(x))
    for k in eachindex(x)
        xd = [_Dual(x[i], i == k ? 1.0 : 0.0) for i in eachindex(x)]
        gradient[k] = _helmholtz(T, number_density, xd, p).d
    end
    projection = sum(x[i] * gradient[i] for i in eachindex(x))
    [a + Z - 1.0 + gradient[i] - projection for i in eachindex(x)]
end

struct _Isotherm{C}
    T::Float64
    x::Vector{Float64}
    parameters::_Parameters
    context::C
    volume_scale::Float64
    pressure_scale::Float64
    cuts::Vector{Float64}
    pressures::Vector{Float64}
end

_pressure_eta(e, c, pressure_scale) = pressure_scale * e * _eos(e, c).Z

function _pressure_slope(e, c, pressure_scale)
    ed = _Dual(e, 1.0)
    result = pressure_scale * ed * _eos(ed, c).Z
    result.v, result.d
end

function _spinodal(lo, hi, c, pressure_scale)
    _, flo = _pressure_slope(lo, c, pressure_scale)
    for iteration in 1:70
        mid = (lo + hi) / 2.0
        _, fm = _pressure_slope(mid, c, pressure_scale)
        if fm == 0.0 || mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    (lo + hi) / 2.0
end

function _isotherm(T, x, p)
    c = _context(T, x, p)
    volume_scale = (pi / 6.0) * NUMBER_DENSITY_FACTOR * c.s3
    pressure_scale = R * T / volume_scale
    isfinite(pressure_scale) && pressure_scale > 0.0 ||
        throw(ConvergenceError("nonfinite isotherm scale"))
    grid = vcat([0.0],
                exp.(collect(range(log(1.0e-14), log(0.02), length=70))),
                collect(range(0.02, ETA_MAX, length=769)))
    sort!(grid)
    unique!(grid)
    turns = Float64[]
    olde = grid[1]
    _, oldd = _pressure_slope(olde, c, pressure_scale)
    for e in grid[2:end]
        _, derivative = _pressure_slope(e, c, pressure_scale)
        isfinite(derivative) ||
            throw(ConvergenceError("nonfinite pressure derivative"))
        if signbit(derivative) != signbit(oldd)
            push!(turns, _spinodal(olde, e, c, pressure_scale))
        end
        olde = e
        oldd = derivative
    end
    cuts = vcat([0.0], turns, [ETA_MAX])
    pressures = [_pressure_eta(e, c, pressure_scale) for e in cuts]
    all(isfinite, pressures) ||
        throw(ConvergenceError("nonfinite pressure on isotherm"))
    _Isotherm(T, copy(x), p, c, volume_scale, pressure_scale, cuts, pressures)
end

# Newton steps stay in a monotonic pressure bracket; bisection is the fallback.
function _pressure_root(iso, P, lo, hi)
    flo = _pressure_eta(lo, iso.context, iso.pressure_scale) - P
    e = P / iso.pressure_scale
    if !(lo < e < hi)
        e = (lo + hi) / 2.0
    end
    best = e
    besterror = Inf
    for iteration in 1:140
        pe, derivative = _pressure_slope(e, iso.context, iso.pressure_scale)
        f = pe - P
        if abs(f) < besterror
            best = e
            besterror = abs(f)
        end
        abs(f) <= 2.0e-11 * P && return e
        if signbit(f) == signbit(flo)
            lo = e
            flo = f
        else
            hi = e
        end
        candidate = e - f / derivative
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2.0
        end
        if candidate == e || candidate == lo || candidate == hi
            break
        end
        e = candidate
    end
    # Dense roots can reach a floating point cancellation floor in pressure.
    besterror <= max(1.0e-6, 2.0e-8 * P) ||
        throw(ConvergenceError("density root did not meet the pressure tolerance"))
    best
end

function _density_roots(iso, P)
    roots = Float64[]
    for j in 1:(length(iso.cuts) - 1)
        lo, hi = iso.cuts[j], iso.cuts[j + 1]
        flo, fhi = iso.pressures[j] - P, iso.pressures[j + 1] - P
        if flo == 0.0 && lo > 0.0
            push!(roots, lo)
        end
        if fhi == 0.0
            push!(roots, hi)
        elseif signbit(flo) != signbit(fhi)
            push!(roots, _pressure_root(iso, P, lo, hi))
        end
    end
    sort!(roots)
    selected = Float64[]
    for e in roots
        _, derivative = _pressure_slope(e, iso.context, iso.pressure_scale)
        if derivative > 0.0 && 0.0 < e < ETA_MAX
            if isempty(selected) || abs(e - selected[end]) > 1.0e-10 * max(e, 1.0e-8)
                push!(selected, e)
            end
        end
    end
    isempty(selected) &&
        throw(ConvergenceError("no mechanically stable density root in the packing domain"))
    selected
end

function _at_pressure(iso, P, phase)
    roots = _density_roots(iso, P)
    if phase == "vapor"
        eta = roots[1]
    elseif phase == "liquid"
        eta = roots[end]
    else
        gibbs = Float64[]
        for e in roots
            q = _eos(e, iso.context)
            push!(gibbs, q.a + q.Z - 1.0 - log(q.Z))
        end
        eta = roots[argmin(gibbs)]
    end
    rho = eta / iso.volume_scale
    q = _eos(eta, iso.context)
    q.Z > 0.0 && isfinite(q.a) && isfinite(q.Z) ||
        throw(ConvergenceError("invalid homogeneous state"))
    mu = _chemical_potential(iso.T, rho, iso.x, iso.parameters, q.a, q.Z)
    lnphi = mu .- log(q.Z)
    all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite fugacity coefficient"))
    (rho=rho, eta=eta, a=q.a, Z=q.Z, mu=mu, lnphi=lnphi,
     pressure_residual=abs(rho * R * iso.T * q.Z - P) / P)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at specified positive molar density.
Pressure can be negative in a metastable continuation of the EOS.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _positive(rho_mol_m3, "molar density")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xx, p)
    eta = (pi / 6.0) * rho * NUMBER_DENSITY_FACTOR * c.s3
    0.0 < eta < ETA_MAX ||
        throw(ArgumentError("density lies outside the physical packing domain"))
    q = _eos(eta, c)
    P = rho * R * T * q.Z
    all(isfinite, (P, q.Z, q.a)) ||
        throw(ConvergenceError("nonfinite EOS evaluation"))
    (P_Pa=P, Z=q.Z, Ares_J_mol=R * T * q.a, eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density vapor root, highest-density liquid root, or
minimum-Gibbs homogeneous root. Sres_J_mol_K uses the ideal gas at the
same T and density, matching the supplied public table.
Sres_PT_J_mol_K uses the ideal gas at the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    mw = _masses(molar_mass_g_mol, length(xx))
    ph = _phase(phase)
    iso = _isotherm(T, xx, p)
    state = _at_pressure(iso, P, ph)
    aT = _helmholtz(_Dual(T, 1.0),
                   state.rho * NUMBER_DENSITY_FACTOR, xx, p).d
    A = R * T * state.a
    U = -R * T^2 * aT
    H = U + R * T * (state.Z - 1.0)
    S = R * (-T * aT - state.a)
    SPT = S + R * log(state.Z)
    all(isfinite, (A, H, S, SPT)) ||
        throw(ConvergenceError("nonfinite caloric property"))
    (rho_mol_m3=state.rho,
     rho_kg_m3=state.rho * sum(xx .* mw) / 1000.0,
     Z=state.Z, Ares_J_mol=A, Hres_J_mol=H,
     Sres_J_mol_K=S, Sres_PT_J_mol_K=SPT,
     Ures_J_mol=U, Gres_J_mol=H - T * SPT,
     lnphi=state.lnphi, mu_res_over_RT=state.mu,
     eta=state.eta, pressure_residual=state.pressure_residual,
     phase=ph, converged=true)
end

function _softmax_binary(q)
    if q >= 0.0
        t = exp(-q)
        [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(q)
        [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

_logsumexp2(a, b) = max(a, b) + log1p(exp(-abs(a - b)))

function _bubble_result(P, y, liquid, vapor, residual, iterations)
    (P_Pa=P, y_vapor=copy(y),
     rho_liquid_mol_m3=liquid.rho,
     rho_vapor_mol_m3=vapor.rho,
     converged=true, fugacity_residual=residual,
     pressure_residual_liquid=liquid.pressure_residual,
     pressure_residual_vapor=vapor.pressure_residual,
     iterations=iterations)
end

function _bubble_failure(x, message)
    (P_Pa=NaN, y_vapor=copy(x),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

# Both branch pressures and both fugacities are recalculated at every trial.
function _bubble_residual(lp, q, isoL)
    if !isfinite(lp) || !isfinite(q) || abs(q) > 700.0
        return nothing
    end
    P = exp(lp)
    isfinite(P) && P > 0.0 || return nothing
    y = _softmax_binary(q)
    try
        liquid = _at_pressure(isoL, P, "liquid")
        # Do not mistake the dilute root below a liquid spinodal for a liquid.
        if length(isoL.cuts) >= 4 && liquid.eta < isoL.cuts[end - 1]
            return nothing
        end
        isoV = _isotherm(isoL.T, y, isoL.parameters)
        vapor = _at_pressure(isoV, P, "vapor")
        liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing
        f = [log(isoL.x[i]) + liquid.lnphi[i] -
             log(y[i]) - vapor.lnphi[i] for i in 1:2]
        all(isfinite, f) || return nothing
        (f=f, P=P, y=y, liquid=liquid, vapor=vapor)
    catch error
        error isa ConvergenceError || rethrow()
        nothing
    end
end

function _bubble_newton(lp, q, isoL)
    current = _bubble_residual(lp, q, isoL)
    current === nothing && return nothing
    for iteration in 1:75
        merit = maximum(abs.(current.f))
        if merit < 2.0e-8
            return _bubble_result(current.P, current.y, current.liquid,
                                  current.vapor, merit, iteration)
        end
        h = 1.0e-4
        columns = Vector{Vector{Float64}}()
        for axis in 1:2
            plus = _bubble_residual(lp + (axis == 1 ? h : 0.0),
                                    q + (axis == 2 ? h : 0.0), isoL)
            minus = _bubble_residual(lp - (axis == 1 ? h : 0.0),
                                     q - (axis == 2 ? h : 0.0), isoL)
            if plus !== nothing && minus !== nothing
                push!(columns, (plus.f .- minus.f) ./ (2.0 * h))
            elseif plus !== nothing
                push!(columns, (plus.f .- current.f) ./ h)
            elseif minus !== nothing
                push!(columns, (current.f .- minus.f) ./ h)
            else
                return nothing
            end
        end
        a, c = columns[1]
        b, d = columns[2]
        determinant = a * d - b * c
        isfinite(determinant) && abs(determinant) > 1.0e-14 ||
            return nothing
        f1, f2 = current.f
        dp = (-d * f1 + b * f2) / determinant
        dq = (c * f1 - a * f2) / determinant
        all(isfinite, (dp, dq)) || return nothing
        limiter = max(1.0, abs(dp), abs(dq) / 2.5)
        dp /= limiter
        dq /= limiter
        accepted = false
        step = 1.0
        for line_iteration in 1:22
            trial = _bubble_residual(lp + step * dp, q + step * dq, isoL)
            if trial !== nothing &&
               maximum(abs.(trial.f)) < merit * (1.0 - 1.0e-4 * step)
                lp += step * dp
                q += step * dq
                current = trial
                accepted = true
                break
            end
            step /= 2.0
        end
        accepted || return nothing
    end
    nothing
end

# Pure-component limits of the binary bubble calculation.
function _pure_bubble(iso, active)
    length(iso.cuts) >= 4 ||
        return _bubble_failure(iso.x, "no separate pure liquid and vapor branches")
    pmaximum = iso.pressures[2]
    pminimum = iso.pressures[end - 1]
    lower = max(iso.pressure_scale * 1.0e-14,
                pminimum > 0.0 ? pminimum * (1.0 + 1.0e-8) : 0.0)
    upper = pmaximum * (1.0 - 1.0e-8)
    0.0 < lower < upper ||
        return _bubble_failure(iso.x, "no positive saturation-pressure bracket")

    function residual(lp)
        P = exp(lp)
        liquid = _at_pressure(iso, P, "liquid")
        vapor = _at_pressure(iso, P, "vapor")
        liquid.rho > vapor.rho * (1.0 + 1.0e-5) ||
            throw(ConvergenceError("coincident saturation roots"))
        (f=liquid.lnphi[active] - vapor.lnphi[active],
         liquid=liquid, vapor=vapor, P=P)
    end

    previous = nothing
    previous_lp = NaN
    for lp in range(log(lower), log(upper), length=180)
        current = try
            residual(lp)
        catch error
            error isa ConvergenceError || rethrow()
            nothing
        end
        current === nothing && continue
        if abs(current.f) < 2.0e-8
            return _bubble_result(current.P, iso.x, current.liquid,
                                  current.vapor, abs(current.f), 0)
        end
        if previous !== nothing && signbit(previous.f) != signbit(current.f)
            lo, hi = previous_lp, lp
            flo = previous.f
            for iteration in 1:100
                mid = (lo + hi) / 2.0
                r = residual(mid)
                if abs(r.f) < 2.0e-8
                    return _bubble_result(r.P, iso.x, r.liquid, r.vapor,
                                          abs(r.f), iteration)
                end
                if signbit(r.f) == signbit(flo)
                    lo = mid
                    flo = r.f
                else
                    hi = mid
                end
            end
        end
        previous = current
        previous_lp = lp
    end
    _bubble_failure(iso.x, "saturation fugacities could not be bracketed")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from component fugacity equality.
A failed search returns converged=false and NaN pressure/densities.
Exact pure endpoints are treated as saturation calculations.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    xx, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter sets"))
    _masses(molar_mass_g_mol, 2)
    isoL = _isotherm(T, xx, p)
    active = findall(z -> z > 0.0, xx)
    length(active) == 1 && return _pure_bubble(isoL, active[1])

    # Estimate liquid fugacities at a generic pressure on the dense branch.
    # No critical-property correlations or reference-case values are used.
    pminimum = length(isoL.cuts) >= 4 ? isoL.pressures[end - 1] : 0.0
    P0 = max(isoL.pressure_scale * 1.0e-5,
             pminimum > 0.0 ? 1.05 * pminimum : 0.0)
    seed = try
        _at_pressure(isoL, P0, "liquid")
    catch error
        error isa ConvergenceError || rethrow()
        nothing
    end
    seed === nothing &&
        return _bubble_failure(xx, "could not initialize the liquid branch")
    w1 = log(xx[1]) + seed.lnphi[1]
    w2 = log(xx[2]) + seed.lnphi[2]
    lp0 = log(P0) + _logsumexp2(w1, w2)
    q0 = w1 - w2
    qx = log(xx[1]) - log(xx[2])
    direction = q0 >= qx ? 1.0 : -1.0

    # Deterministic alternative starts make the solve independent of call order
    # and help when the ideal-vapor initialization lies beyond a spinodal.
    for qseed in (q0, q0 + 1.5 * direction, q0 - 1.5 * direction,
                  qx + 2.0 * direction)
        for shift in (0.0, -0.7, 0.7, -1.5, 1.5, -3.0, 2.3)
            result = _bubble_newton(lp0 + shift, qseed, isoL)
            result !== nothing && return result
        end
    end
    _bubble_failure(xx, "no distinct liquid-vapor fugacity solution found")
end

end