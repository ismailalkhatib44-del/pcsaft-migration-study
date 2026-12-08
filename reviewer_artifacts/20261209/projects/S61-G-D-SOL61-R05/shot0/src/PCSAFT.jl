module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

# Non-associating PC-SAFT: Gross and Sadowski, I&EC Research 40 (2001).
# Parameters and coefficients follow the supplied Gross implementation.
const R = 8.31446261815324
const N_AV = 6.02214076e23
const K_B = R / N_AV
const ETA_MAX = pi / (3 * sqrt(2.0))
const ETA_CUT = ETA_MAX * (1 - 1e-10)

const A0 = (
    0.91056314451539, 0.63612814494991, 2.68613478913903,
    -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123,
)
const A1 = (
    -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
    -33.7469229297323,
)
const A2 = (
    -0.09061483509767, 0.45278428063920, 0.59627007280101,
    -1.72418291311787, -4.13021125311661, 13.7766318697211,
    -8.67284703679646,
)
# The multipliers are part of the definition of the b coefficients,
# rather than polynomial-derivative multipliers.
const B0 = (
    0.72409469413165, 2 * 1.11913959304690, 3 * -1.33419498282114,
    4 * -5.25089420371162, 5 * 5.37112827253230,
    6 * 34.4252230677698, 7 * -50.8003365888685,
)
const B1 = (
    -0.57554980753450, 2 * 0.34975477607218, 3 * 1.29752244631769,
    4 * -4.30386791194303, 5 * 38.5344528930499,
    6 * -26.9710769414608, 7 * -23.6010990650801,
)
const B2 = (
    0.09768831158356, 2 * -0.12787874908050, 3 * -3.05195205099107,
    4 * 5.16051899359931, 5 * -7.76088601041257,
    6 * 15.6044623461691, 7 * -4.23812936930675,
)

# A scalar carrying a value and its first two directional derivatives.
# All thermodynamic derivatives are propagated through the same kernel.
struct _D2
    v::Float64
    d::Float64
    dd::Float64
end
_D2(v::Real) = _D2(Float64(v), 0.0, 0.0)

Base.:+(a::_D2, b::_D2) = _D2(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::_D2, b::Real) = a + _D2(b)
Base.:+(a::Real, b::_D2) = _D2(a) + b
Base.:-(a::_D2) = _D2(-a.v, -a.d, -a.dd)
Base.:-(a::_D2, b::_D2) = a + (-b)
Base.:-(a::_D2, b::Real) = a - _D2(b)
Base.:-(a::Real, b::_D2) = _D2(a) - b
Base.:*(a::_D2, b::_D2) = _D2(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2 * a.d * b.d + a.v * b.dd,
)
Base.:*(a::_D2, b::Real) = a * _D2(b)
Base.:*(a::Real, b::_D2) = _D2(a) * b

function Base.inv(a::_D2)
    v = inv(a.v)
    return _D2(v, -a.d * v^2, 2 * a.d^2 * v^3 - a.dd * v^2)
end
Base.:/(a::_D2, b::_D2) = a * inv(b)
Base.:/(a::_D2, b::Real) = a * inv(_D2(b))
Base.:/(a::Real, b::_D2) = _D2(a) * inv(b)

function Base.:^(a::_D2, n::Integer)
    n == 0 && return _D2(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    v = a.v^n
    first = n * a.v^(n - 1)
    second = n * (n - 1) * a.v^(n - 2)
    return _D2(v, first * a.d, first * a.dd + second * a.d^2)
end
Base.literal_pow(::typeof(^), a::_D2, ::Val{n}) where {n} = a^n

function Base.exp(a::_D2)
    v = exp(a.v)
    return _D2(v, v * a.d, v * (a.dd + a.d^2))
end
function Base.log(a::_D2)
    return _D2(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
end
function Base.log1p(a::_D2)
    v = 1 + a.v
    return _D2(log1p(a.v), a.d / v, a.dd / v - (a.d / v)^2)
end

struct _Failure <: Exception
    message::String
end
Base.showerror(io::IO, e::_Failure) = print(io, e.message)

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    a = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numeric values"))
    end
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _number(v, name; allow_zero=false)
    v isa Real || throw(ArgumentError("$name must be real"))
    a = Float64(v)
    isfinite(a) || throw(ArgumentError("$name must be finite"))
    if allow_zero
        a >= 0 || throw(ArgumentError("$name must be nonnegative"))
    else
        a > 0 || throw(ArgumentError("$name must be positive"))
    end
    return a
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter vector dimensions disagree"))
    all(>(0), mm) && all(>(0), ss) && all(>(0), ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be n by n"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            tol = 1e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i]))
            abs(kk[i, j] - kk[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    sig3 = zeros(n, n)
    energy = zeros(n, n)
    for i in 1:n, j in 1:n
        sig3[i, j] = (0.5 * ss[i] + 0.5 * ss[j])^3
        energy[i, j] = (1 - kk[i, j]) * sqrt(ee[i]) * sqrt(ee[j])
    end
    all(isfinite, sig3) && all(isfinite, energy) ||
        throw(ArgumentError("parameters exceed the supported Float64 range"))
    return _Model(mm, ss, ee, sig3, energy)
end

function _composition(x, n; allow_scalar=false)
    xx = if allow_scalar && x isa Real
        n == 2 ? [Float64(x), 1 - Float64(x)] : [Float64(x)]
    else
        _vector(x, "x")
    end
    length(xx) == n || throw(ArgumentError("composition dimension disagrees"))
    all(isfinite, xx) && all(>=(0), xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(xx)
    total > 0 && abs(total - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ total
end

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n || throw(ArgumentError("molar mass dimension disagrees"))
    all(>(0), mm) || throw(ArgumentError("molar masses must be positive"))
    return mm
end

function _phase(phase)
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = String(phase)
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

_constants(x) = [_D2(v) for v in x]

# rho is molecular number density in angstrom^-3, never molar density.
# Composition is deliberately not normalized inside this kernel:
# chemical-potential derivatives require independent x coordinates.
function _helmholtz(T::_D2, rho::_D2, x::Vector{_D2}, model::_Model)
    n = length(x)
    diam = Vector{_D2}(undef, n)
    mean_m = _D2(0.0)
    q0 = _D2(0.0)
    q1 = _D2(0.0)
    q2 = _D2(0.0)
    q3 = _D2(0.0)
    for i in 1:n
        diam[i] = model.sigma[i] *
            (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
        w = x[i] * model.m[i]
        mean_m = mean_m + w
        q0 = q0 + w
        q1 = q1 + w * diam[i]
        q2 = q2 + w * diam[i]^2
        q3 = q3 + w * diam[i]^3
    end
    q0 = (pi / 6) * q0
    q1 = (pi / 6) * q1
    q2 = (pi / 6) * q2
    q3 = (pi / 6) * q3

    eta = rho * q3
    s = 1 - eta
    zeta2 = rho * q2

    # Algebraically identical to A.6, with no divisions by rho or eta.
    v1 = q1 * q2 / (q0 * q3)
    v2 = q2^3 / (q0 * q3^2)
    ahs = 3 * v1 * eta / s + v2 * eta / s^2 +
        (v2 - 1) * log1p(-eta)
    ahc = mean_m * ahs
    for i in 1:n
        contact_d = 0.5 * diam[i]
        gii = 1 / s + 3 * contact_d * zeta2 / s^2 +
            2 * (contact_d * zeta2)^2 / s^3
        ahc = ahc - x[i] * (model.m[i] - 1) * log(gii)
    end

    f = 1 - 1 / mean_m
    g = f * (1 - 2 / mean_m)
    I1 = _D2(0.0)
    I2 = _D2(0.0)
    for j in 7:-1:1
        aj = A0[j] + f * A1[j] + g * A2[j]
        bj = B0[j] + f * B1[j] + g * B2[j]
        I1 = I1 * eta + aj
        I2 = I2 * eta + bj
    end
    order1 = _D2(0.0)
    order2 = _D2(0.0)
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        u = model.energy[i, j] / T
        order1 = order1 + w * u
        order2 = order2 + w * u^2
    end

    # A.11 with its documented missing power -1 restored.
    C1 = 1 / (
        1 + mean_m * (8 * eta - 2 * eta^2) / s^4 +
        (1 - mean_m) *
        (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (s * (2 - eta))^2
    )
    return ahc - 2 * pi * rho * I1 * order1 -
        pi * rho * mean_m * C1 * I2 * order2
end

function _q3(T, x, model)
    q = 0.0
    for i in eachindex(x)
        d = model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
        q += x[i] * model.m[i] * d^3
    end
    q *= pi / 6
    isfinite(q) && q > 0 ||
        throw(_Failure("mixture moments are outside the numerical range"))
    return q
end

struct _Sample
    eta::Float64
    rho::Float64
    P::Float64
    Z::Float64
    a::Float64
    slope::Float64
end

function _sample(T, eta, x, model, q3)
    rho_A = eta / q3
    a = _helmholtz(_D2(T), _D2(rho_A, 1 / q3, 0.0), _constants(x), model)
    Z = 1 + eta * a.d
    rho_mol = rho_A * (1e30 / N_AV)
    P = R * T * rho_mol * Z
    scale = R * T * (1e30 / N_AV) / q3
    slope = scale * (Z + eta * (a.d + eta * a.dd))
    all(isfinite, (rho_mol, P, Z, a.v, slope)) ||
        throw(_Failure("nonfinite equation-of-state result"))
    return _Sample(eta, rho_mol, P, Z, a.v, slope)
end

_cross(a, b) = (a < 0 && b > 0) || (a > 0 && b < 0)

function _unique_eta(values)
    a = sort!(collect(values))
    out = Float64[]
    for v in a
        if isempty(out) || abs(v - out[end]) >
            1e-9 * max(abs(v), abs(out[end]), 1e-14)
            push!(out, v)
        end
    end
    return out
end

function _slope_root(T, x, model, q3, lo, hi)
    flo = _sample(T, lo, x, model, q3).slope
    for iteration in 1:90
        mid = lo + (hi - lo) / 2
        fm = _sample(T, mid, x, model, q3).slope
        fm == 0 && return mid
        hi - lo <= 16 * eps(max(abs(mid), floatmin(Float64))) && return mid
        if _cross(flo, fm)
            hi = mid
        else
            lo = mid
            flo = fm
        end
    end
    return lo + (hi - lo) / 2
end

# Refining sampled extrema of dP/deta helps resolve narrow spinodal
# intervals near a critical point without a third thermodynamic derivative.
function _slope_extremum(T, x, model, q3, lo, hi, direction)
    golden = (sqrt(5.0) - 1) / 2
    c = hi - golden * (hi - lo)
    d = lo + golden * (hi - lo)
    fc = direction * _sample(T, c, x, model, q3).slope
    fd = direction * _sample(T, d, x, model, q3).slope
    for iteration in 1:65
        if fc < fd
            hi = d
            d = c
            fd = fc
            c = hi - golden * (hi - lo)
            fc = direction * _sample(T, c, x, model, q3).slope
        else
            lo = c
            c = d
            fc = fd
            d = lo + golden * (hi - lo)
            fd = direction * _sample(T, d, x, model, q3).slope
        end
    end
    return fc < fd ? c : d
end

struct _Profile
    q3::Float64
    grid::Vector{Float64}
    samples::Vector{_Sample}
    stationary::Vector{Float64}
end

function _profile(T, x, model)
    q3 = _q3(T, x, model)
    grid = vcat(
        collect(range(0.0, ETA_CUT; length=513)),
        [10.0^v for v in range(-14.0, -1.0; length=121)],
    )
    sort!(grid)
    unique!(grid)
    samples = [_sample(T, eta, x, model, q3) for eta in grid]
    stationary = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = samples[i], samples[i + 1]
        a.slope == 0 && push!(stationary, a.eta)
        if _cross(a.slope, b.slope)
            push!(stationary, _slope_root(T, x, model, q3, a.eta, b.eta))
        end
    end
    for i in 2:(length(grid) - 1)
        left, mid, right = samples[i - 1], samples[i], samples[i + 1]
        direction = if mid.slope < left.slope && mid.slope <= right.slope
            1.0
        elseif mid.slope > left.slope && mid.slope >= right.slope
            -1.0
        else
            0.0
        end
        direction == 0 && continue
        e = _slope_extremum(T, x, model, q3, left.eta, right.eta, direction)
        se = _sample(T, e, x, model, q3)
        if _cross(left.slope, se.slope)
            push!(stationary, _slope_root(T, x, model, q3, left.eta, e))
        end
        if _cross(se.slope, right.slope)
            push!(stationary, _slope_root(T, x, model, q3, e, right.eta))
        end
    end
    stationary = [v for v in _unique_eta(stationary) if 0 < v < ETA_CUT]
    return _Profile(q3, grid, samples, stationary)
end

function _pressure_root(T, P, x, model, q3, lo, hi)
    flo = _sample(T, lo, x, model, q3).P - P
    scale = R * T * (1e30 / N_AV) / q3
    ideal_eta = P / scale
    eta = lo < ideal_eta < hi ? ideal_eta : lo + (hi - lo) / 2
    tolerance = max(5e-11 * P, 8 * eps(P))
    for iteration in 1:110
        s = _sample(T, eta, x, model, q3)
        f = s.P - P
        abs(f) <= tolerance && return s
        if _cross(flo, f)
            hi = eta
        else
            lo = eta
            flo = f
        end
        trial = s.slope == 0 ? NaN : eta - f / s.slope
        if !isfinite(trial) || !(lo < trial < hi) ||
            abs(trial - eta) <= 2 * eps(max(abs(eta), floatmin(Float64)))
            trial = lo + (hi - lo) / 2
        end
        trial == eta && return nothing
        eta = trial
    end
    return nothing
end

function _roots(T, P, x, model, profile)
    q3 = profile.q3
    candidates = _Sample[]
    tolerance = max(5e-11 * P, 8 * eps(P))
    bounds = vcat(0.0, profile.stationary, ETA_CUT)
    bs = [_sample(T, eta, x, model, q3) for eta in bounds]
    for i in eachindex(bs)
        s = bs[i]
        if s.eta > 0 && abs(s.P - P) <= tolerance
            push!(candidates, s)
        end
    end
    for i in 1:(length(bs) - 1)
        a, b = bs[i], bs[i + 1]
        if _cross(a.P - P, b.P - P)
            root = _pressure_root(T, P, x, model, q3, a.eta, b.eta)
            root === nothing || push!(candidates, root)
        end
    end
    # Also retain direct grid brackets if stationary-point localization
    # missed an unusual additional loop.
    for i in 1:(length(profile.samples) - 1)
        a, b = profile.samples[i], profile.samples[i + 1]
        if _cross(a.P - P, b.P - P)
            root = _pressure_root(T, P, x, model, q3, a.eta, b.eta)
            root === nothing || push!(candidates, root)
        end
    end
    sort!(candidates; by=s -> s.eta)
    roots = _Sample[]
    for s in candidates
        s.eta > 0 && s.Z > 0 && s.slope >= 0 || continue
        if isempty(roots) || abs(s.eta - roots[end].eta) >
            1e-9 * max(s.eta, roots[end].eta, 1e-14)
            push!(roots, s)
        elseif abs(s.P - P) < abs(roots[end].P - P)
            roots[end] = s
        end
    end
    return roots
end

_gdim(s) = s.a + s.Z - 1 - log(s.Z)

function _choose(roots, phase)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    return roots[argmin([_gdim(s) for s in roots])]
end

function _lnphi(T, x, model, s, q3)
    rho_A = s.eta / q3
    derivatives = zeros(length(x))
    for k in eachindex(x)
        xd = _constants(x)
        xd[k] = _D2(x[k], 1.0, 0.0)
        derivatives[k] = _helmholtz(_D2(T), _D2(rho_A), xd, model).d
    end
    correction = sum(x .* derivatives)
    result = [_gdim(s) + derivatives[k] - correction for k in eachindex(x)]
    all(isfinite, result) || throw(_Failure("nonfinite fugacity coefficients"))
    return result
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN,
        Sres_J_mol_K=NaN, lnphi=fill(NaN, n), converged=false,
        rho_mass_kg_m3=NaN, Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
        packing_fraction=NaN, message=message,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous one- or two-component state. `phase` is "stable",
"vapor", or "liquid". Required entropy is the density-reference residual
entropy used by the supplied public table. `Sres_PT_J_mol_K` additionally
returns the pressure-reference residual entropy of Appendix A.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _number(T_K, "T_K")
    P = _number(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xx = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    selected = _phase(phase)
    try
        profile = _profile(T, xx, model)
        roots = _roots(T, P, xx, model, profile)
        isempty(roots) && return _state_failure(n, "no mechanically stable density root")
        s = _choose(roots, selected)
        lnphi = _lnphi(T, xx, model, s, profile.q3)
        rho_A = s.eta / profile.q3
        aT = _helmholtz(_D2(T, 1.0, 0.0), _D2(rho_A), _constants(xx), model).d
        A = R * T * s.a
        H = R * T * (s.Z - 1 - T * aT)
        S = -R * (s.a + T * aT)
        SP = S + R * log(s.Z)
        G = R * T * _gdim(s)
        mass_density = s.rho * sum(xx .* masses) / 1000
        all(isfinite, (A, H, S, SP, G, mass_density)) ||
            throw(_Failure("nonfinite state properties"))
        return (
            rho_mol_m3=s.rho, Z=s.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, lnphi=lnphi, converged=true,
            rho_mass_kg_m3=mass_density, Sres_PT_J_mol_K=SP,
            Gres_J_mol=G, packing_fraction=s.eta, message="",
        )
    catch e
        e isa _Failure || rethrow()
        return _state_failure(n, e.message)
    end
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate pressure and residual Helmholtz energy at fixed molar density.
Zero density returns the ideal-gas limit. A finite negative pressure in
an unstable region is an evaluated EOS result, not a density-solver success.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _number(T_K, "T_K")
    rho = _number(rho_mol_m3, "rho_mol_m3"; allow_zero=true)
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    try
        q3 = _q3(T, xx, model)
        eta = rho * (N_AV / 1e30) * q3
        isfinite(eta) && eta < ETA_MAX ||
            throw(DomainError(rho, "density exceeds the physical packing domain"))
        s = _sample(T, eta, xx, model, q3)
        return (
            P_Pa=s.P, Z=s.Z, Ares_J_mol=R * T * s.a, converged=true,
            mechanically_stable=s.slope >= 0, packing_fraction=eta,
            message="",
        )
    catch e
        e isa _Failure || rethrow()
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
                mechanically_stable=false, packing_fraction=NaN,
                message=e.message)
    end
end

function _logsum(a, b)
    t = max(a, b)
    return t + log(exp(a - t) + exp(b - t))
end

function _logistic(u)
    if u >= 0
        e = exp(-u)
        return [1 / (1 + e), e / (1 + e)]
    else
        e = exp(u)
        return [e / (1 + e), 1 / (1 + e)]
    end
end

function _pure_model(model, k)
    return _model([model.m[k]], [model.sigma[k]], [model.epsilon[k]], zeros(1, 1))
end

function _pure_eval(T, P, model, profile)
    roots = _roots(T, P, [1.0], model, profile)
    length(roots) >= 2 || return nothing
    vapor, liquid = first(roots), last(roots)
    liquid.rho > vapor.rho * (1 + 1e-7) || return nothing
    f = _gdim(liquid) - _gdim(vapor)
    return (P=P, liquid=liquid, vapor=vapor, f=f)
end

function _pure_saturation(T, model)
    profile = _profile(T, [1.0], model)
    length(profile.stationary) >= 2 || return nothing
    natural = R * T * (1e30 / N_AV) / profile.q3
    stationary = [_sample(T, v, [1.0], model, profile.q3)
                  for v in profile.stationary]
    for k in 1:(length(stationary) - 1)
        upper = stationary[k].P
        lower = stationary[k + 1].P
        upper > max(lower, 0.0) || continue
        loghi = log(upper) - 1e-9
        loglo = lower > 0 ? log(lower) + 1e-9 :
            max(log(natural) - 600, log(floatmin(Float64)) + 5)
        loglo < loghi || continue
        previous = nothing
        previous_lp = 0.0
        for lp in range(loglo, loghi; length=161)
            current = _pure_eval(T, exp(lp), model, profile)
            current === nothing && continue
            if abs(current.f) <= 1e-10 &&
                current.liquid.rho > current.vapor.rho * (1 + 1e-5)
                return (evaluation=current, iterations=0)
            end
            if previous !== nothing && _cross(previous.f, current.f)
                lo, hi = previous_lp, lp
                flo = previous.f
                for iteration in 1:100
                    mid = lo + (hi - lo) / 2
                    e = _pure_eval(T, exp(mid), model, profile)
                    e === nothing && break
                    if abs(e.f) <= 1e-10 &&
                        e.liquid.rho > e.vapor.rho * (1 + 1e-5)
                        return (evaluation=e, iterations=iteration)
                    end
                    if _cross(flo, e.f)
                        hi = mid
                    else
                        lo = mid
                        flo = e.f
                    end
                end
            end
            previous = current
            previous_lp = lp
        end
    end
    return nothing
end

function _bubble_eval(T, x, model, lprofile, cache, lp, u)
    isfinite(lp) && isfinite(u) && -700 < lp < 700 && abs(u) <= 700 ||
        return nothing
    P = exp(lp)
    try
        lroots = _roots(T, P, x, model, lprofile)
        isempty(lroots) && return nothing
        liquid = last(lroots)
        y = _logistic(u)
        if length(cache) > 128
            empty!(cache)
        end
        vprofile = get!(cache, u) do
            _profile(T, y, model)
        end
        vroots = _roots(T, P, y, model, vprofile)
        isempty(vroots) && return nothing
        vapor = first(vroots)
        liquid.rho > vapor.rho * (1 + 1e-7) || return nothing
        lphi = _lnphi(T, x, model, liquid, lprofile.q3)
        vphi = _lnphi(T, y, model, vapor, vprofile.q3)
        f = (
            log(x[1]) + lphi[1] - log(y[1]) - vphi[1],
            log(x[2]) + lphi[2] - log(y[2]) - vphi[2],
        )
        merit = max(abs(f[1]), abs(f[2]))
        isfinite(merit) || return nothing
        return (P=P, y=y, liquid=liquid, vapor=vapor, f=f, merit=merit)
    catch e
        e isa _Failure || rethrow()
        return nothing
    end
end

function _difference(plus, minus, base, h)
    if plus !== nothing && minus !== nothing
        return ((plus.f[1] - minus.f[1]) / (2 * h),
                (plus.f[2] - minus.f[2]) / (2 * h))
    elseif plus !== nothing
        return ((plus.f[1] - base.f[1]) / h,
                (plus.f[2] - base.f[2]) / h)
    elseif minus !== nothing
        return ((base.f[1] - minus.f[1]) / h,
                (base.f[2] - minus.f[2]) / h)
    end
    return nothing
end

function _bubble_newton(T, x, model, lprofile, cache, lp, u)
    current = _bubble_eval(T, x, model, lprofile, cache, lp, u)
    current === nothing && return nothing
    for iteration in 1:70
        if current.merit <= 2e-9
            current.liquid.rho > current.vapor.rho * (1 + 1e-5) || return nothing
            return (evaluation=current, iterations=iteration)
        end
        h = 2e-4
        cp = _difference(
            _bubble_eval(T, x, model, lprofile, cache, lp + h, u),
            _bubble_eval(T, x, model, lprofile, cache, lp - h, u),
            current, h,
        )
        cu = _difference(
            _bubble_eval(T, x, model, lprofile, cache, lp, u + h),
            _bubble_eval(T, x, model, lprofile, cache, lp, u - h),
            current, h,
        )
        cp === nothing && return nothing
        cu === nothing && return nothing
        j11, j21 = cp
        j12, j22 = cu
        f1, f2 = current.f
        determinant = j11 * j22 - j12 * j21
        scale = max(abs(j11), abs(j12), abs(j21), abs(j22))
        if abs(determinant) > 1e-14 * (1 + scale^2)
            dp = (-j22 * f1 + j12 * f2) / determinant
            du = (j21 * f1 - j11 * f2) / determinant
        else
            damping = 1e-5 * (1 + scale^2)
            a = j11^2 + j21^2 + damping
            b = j11 * j12 + j21 * j22
            c = j12^2 + j22^2 + damping
            v1 = -(j11 * f1 + j21 * f2)
            v2 = -(j12 * f1 + j22 * f2)
            det = a * c - b^2
            isfinite(det) && det > 0 || return nothing
            dp = (c * v1 - b * v2) / det
            du = (a * v2 - b * v1) / det
        end
        isfinite(dp) && isfinite(du) || return nothing
        limiter = max(1.0, abs(dp) / 2, abs(du) / 6)
        dp /= limiter
        du /= limiter
        accepted = false
        for backtrack in 0:13
            alpha = 0.5^backtrack
            trial_lp = lp + alpha * dp
            trial_u = u + alpha * du
            trial = _bubble_eval(T, x, model, lprofile, cache, trial_lp, trial_u)
            if trial !== nothing &&
                (trial.merit < current.merit * (1 - 1e-4 * alpha) ||
                 trial.merit <= 2e-9)
                lp, u, current = trial_lp, trial_u, trial
                accepted = true
                break
            end
        end
        if !accepted
            # Damped fugacity substitution supplies a fallback direction.
            v1 = log(current.y[1]) + current.f[1]
            v2 = log(current.y[2]) + current.f[2]
            dlp = _logsum(v1, v2)
            target_u = v1 - v2
            for backtrack in 1:12
                alpha = 0.5^backtrack
                trial_lp = lp + alpha * dlp
                trial_u = u + alpha * (target_u - u)
                trial = _bubble_eval(T, x, model, lprofile, cache, trial_lp, trial_u)
                if trial !== nothing && trial.merit < current.merit
                    lp, u, current = trial_lp, trial_u, trial
                    accepted = true
                    break
                end
            end
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_seeds(T, x, model, profile)
    natural = R * T * (1e30 / N_AV) / profile.q3
    pressures = natural .* [1e-8, 1e-6, 1e-4, 1e-3, 0.003, 0.01, 0.03, 0.1, 0.3]
    stationary = [_sample(T, eta, x, model, profile.q3) for eta in profile.stationary]
    for s in stationary
        if s.P > 0
            append!(pressures, [0.9 * s.P, 1.01 * s.P, 1.1 * s.P])
        end
    end
    for i in 1:(length(stationary) - 1)
        a, b = stationary[i].P, stationary[i + 1].P
        if a > max(b, 0.0)
            low = max(b, 1e-8 * natural)
            for fraction in (0.25, 0.5, 0.75)
                push!(pressures, low + fraction * (a - low))
            end
        end
    end
    sort!(pressures)
    unique!(pressures)
    seeds = Tuple{Float64,Float64}[]
    ux = log(x[1]) - log(x[2])
    for P in pressures
        isfinite(P) && P > 0 || continue
        roots = _roots(T, P, x, model, profile)
        isempty(roots) && continue
        liquid = last(roots)
        lphi = _lnphi(T, x, model, liquid, profile.q3)
        f1 = log(x[1]) + lphi[1] + log(P)
        f2 = log(x[2]) + lphi[2] + log(P)
        estimate_lp = _logsum(f1, f2)
        estimate_u = clamp(f1 - f2, -700.0, 700.0)
        push!(seeds, (estimate_lp, estimate_u))
        push!(seeds, (log(P), estimate_u))
    end
    for factor in (0.001, 0.01, 0.03, 0.1)
        for shift in (-4.0, 4.0)
            push!(seeds, (log(natural * factor), clamp(ux + shift, -700.0, 700.0)))
        end
    end
    filtered = Tuple{Float64,Float64}[]
    for seed in seeds
        lp, u = seed
        isfinite(lp) && isfinite(u) && -700 < lp < 700 || continue
        if !any(abs(lp - other[1]) < 0.03 && abs(u - other[2]) < 0.05
                for other in filtered)
            push!(filtered, seed)
        end
    end
    return filtered
end

function _bubble_failure(n, message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n), rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN, converged=false,
        equilibrium_residual=NaN, iterations=0, message=message,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point by matching component fugacities.
`x_liquid` is a normalized vector; a scalar binary component-1 fraction is
also accepted. Pure endpoints, and one-component input, use saturation.
A distinct vapor/liquid solution is required for convergence.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _number(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n; allow_scalar=true)
    _masses(molar_mass_g_mol, n)
    try
        if n == 1 || any(==(0.0), x)
            k = argmax(x)
            saturation = _pure_saturation(T, _pure_model(model, k))
            saturation === nothing &&
                return _bubble_failure(n, "no distinct pure-fluid saturation solution")
            e = saturation.evaluation
            y = zeros(n)
            y[k] = 1.0
            return (
                P_Pa=e.P, y_vapor=y, rho_liquid_mol_m3=e.liquid.rho,
                rho_vapor_mol_m3=e.vapor.rho, converged=true,
                equilibrium_residual=abs(e.f), iterations=saturation.iterations,
                message="",
            )
        end
        profile = _profile(T, x, model)
        cache = Dict{Float64,_Profile}()
        seeds = _bubble_seeds(T, x, model, profile)
        ranked = Tuple{Float64,Float64,Float64}[]
        for (lp, u) in seeds
            e = _bubble_eval(T, x, model, profile, cache, lp, u)
            e === nothing || push!(ranked, (e.merit, lp, u))
        end
        sort!(ranked; by=first)
        for seed in Iterators.take(ranked, 20)
            solution = _bubble_newton(T, x, model, profile, cache, seed[2], seed[3])
            solution === nothing && continue
            e = solution.evaluation
            return (
                P_Pa=e.P, y_vapor=e.y ./ sum(e.y),
                rho_liquid_mol_m3=e.liquid.rho,
                rho_vapor_mol_m3=e.vapor.rho, converged=true,
                equilibrium_residual=e.merit, iterations=solution.iterations,
                message="",
            )
        end
        return _bubble_failure(n, "no converged distinct vapor/liquid bubble solution")
    catch e
        e isa _Failure || rethrow()
        return _bubble_failure(n, e.message)
    end
end

end