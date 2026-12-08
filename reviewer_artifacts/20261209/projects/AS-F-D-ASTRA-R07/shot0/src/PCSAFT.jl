module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-10)
const ETA_CONVERSION = (pi / 6.0) * N_A * 1.0e-30

# Gross and Sadowski (2001), Table 1. Entries correspond to powers 0:6.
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

# A directional second-order jet. dd is the second derivative, not its
# Taylor coefficient. Only the operations required by the EOS are defined.
struct _Jet
    v::Float64
    d::Float64
    dd::Float64
end

_Jet(v::Real) = _Jet(Float64(v), 0.0, 0.0)

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:-(a::_Jet, b::_Jet) = _Jet(a.v - b.v, a.d - b.d, a.dd - b.dd)
Base.:-(a::_Jet) = _Jet(-a.v, -a.d, -a.dd)
Base.:*(a::_Jet, b::_Jet) = _Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd,
)

function Base.inv(a::_Jet)
    v = inv(a.v)
    return _Jet(v, -a.d * v^2, 2.0 * a.d^2 * v^3 - a.dd * v^2)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:+(a::_Jet, b::Real) = a + _Jet(b)
Base.:+(a::Real, b::_Jet) = _Jet(a) + b
Base.:-(a::_Jet, b::Real) = a - _Jet(b)
Base.:-(a::Real, b::_Jet) = _Jet(a) - b
Base.:*(a::_Jet, b::Real) = a * _Jet(b)
Base.:*(a::Real, b::_Jet) = _Jet(a) * b
Base.:/(a::_Jet, b::Real) = a / _Jet(b)
Base.:/(a::Real, b::_Jet) = _Jet(a) / b

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0)
    n == 1 && return a
    v = a.v^n
    first = n * a.v^(n - 1)
    second = n * (n - 1) * a.v^(n - 2)
    return _Jet(v, first * a.d, first * a.dd + second * a.d^2)
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    return _Jet(v, v * a.d, v * (a.dd + a.d^2))
end

function Base.log(a::_Jet)
    return _Jet(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
end

function Base.log1p(a::_Jet)
    q = 1.0 + a.v
    return _Jet(log1p(a.v), a.d / q, a.dd / q - (a.d / q)^2)
end

struct _Model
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

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64[v for v in value]
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _inputs(T, x, m, sigma, epsilon, kij; masses=nothing)
    temperature = _positive(T, "T_K")
    composition = _vector(x, "x")
    n = length(composition)
    n in (1, 2) ||
        throw(ArgumentError("exactly one or two components are supported"))
    all(v -> v >= 0.0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total

    segments = _vector(m, "m")
    diameters = _vector(sigma, "sigma_A")
    energies = _vector(epsilon, "epsilon_K")
    for (values, name) in ((segments, "m"), (diameters, "sigma_A"),
                           (energies, "epsilon_K"))
        length(values) == n ||
            throw(ArgumentError("$name must have the same length as x"))
        all(v -> v > 0.0, values) ||
            throw(ArgumentError("$name must contain positive values"))
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    interactions = Matrix{Float64}(kij)
    all(isfinite, interactions) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(interactions[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            a, b = interactions[i, j], interactions[j, i]
            abs(a - b) <= 1.0e-12 * max(1.0, abs(a), abs(b)) ||
                throw(ArgumentError("kij must be symmetric"))
            interactions[i, j] = interactions[j, i] = 0.5 * a + 0.5 * b
        end
    end

    mass_vector = nothing
    if masses !== nothing
        mass_vector = _vector(masses, "molar_mass_g_mol")
        length(mass_vector) == n ||
            throw(ArgumentError("molar_mass_g_mol must have the same length as x"))
        all(v -> v > 0.0, mass_vector) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    model = _Model(segments, diameters, energies, interactions)
    return temperature, composition, model, mass_vector
end

# All composition dependence remains inside this function. It can therefore
# be evaluated with temperature or composition jets without normalizing them.
function _prepare(T, x, model::_Model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]

    m0 = 0.0
    m1 = 0.0
    m2 = 0.0
    m3 = 0.0
    for i in 1:n
        weight = x[i] * model.m[i]
        m0 += weight
        m1 += weight * d[i]
        m2 += weight * d[i]^2
        m3 += weight * d[i]^3
    end

    c1 = (m0 - 1.0) / m0
    c2 = (m0 - 1.0) * (m0 - 2.0) / m0^2
    a = ntuple(j -> A0[j] + c1 * A1[j] + c2 * A2[j], 7)
    b = ntuple(j -> B0[j] + c1 * B1[j] + c2 * B2[j], 7)

    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * model.sigma[i] + 0.5 * model.sigma[j]
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1.0 - model.kij[i, j]) / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        s1 += weight * eij
        s2 += weight * eij^2
    end

    return (
        mbar=m0,
        third=m3,
        gamma=ETA_CONVERSION * m3,
        ratio=m2 / m3,
        r1=m1 * m2 / (m0 * m3),
        r2=(m2 / m3)^2 * (m2 / m0),
        d=d,
        bond=[x[i] * (model.m[i] - 1.0) for i in 1:n],
        a=a,
        b=b,
        s1=s1,
        s2=s2,
    )
end

function _polynomial(coefficients, eta)
    value = coefficients[7]
    for j in 6:-1:1
        value = value * eta + coefficients[j]
    end
    return value
end

# Reduced residual Helmholtz energy Ares/(nRT), Appendix A.3--A.19.
# Moment ratios remove the apparent zero-density singularities in A.6.
function _alpha(eta, w)
    q = 1.0 - eta
    zeta2 = eta * w.ratio
    ahs = 3.0 * w.r1 * eta / q +
          w.r2 * eta / q^2 +
          (w.r2 - 1.0) * log1p(-eta)

    ahc = w.mbar * ahs
    for i in eachindex(w.bond)
        gminus1 = eta / q +
                  1.5 * w.d[i] * zeta2 / q^2 +
                  0.5 * w.d[i]^2 * zeta2^2 / q^3
        ahc -= w.bond[i] * log1p(gminus1)
    end

    h1 = (8.0 * eta - 2.0 * eta^2) / q^4
    h2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
          2.0 * eta^4) / (q * (2.0 - eta))^2
    C1 = inv(1.0 + w.mbar * h1 + (1.0 - w.mbar) * h2)
    I1 = _polynomial(w.a, eta)
    I2 = _polynomial(w.b, eta)
    adisp = -(6.0 * eta / w.third) *
            (2.0 * I1 * w.s1 + w.mbar * C1 * I2 * w.s2)
    return ahc + adisp
end

function _eta_eos(eta::Float64, w)
    a = _alpha(_Jet(eta, 1.0, 0.0), w)
    zres = eta * a.d
    Z = 1.0 + zres
    return (
        a=a.v,
        da=a.d,
        dda=a.dd,
        Z=Z,
        Q=eta * Z,
        D=1.0 + 2.0 * eta * a.d + eta^2 * a.dd,
    )
end

struct _Branch
    lo::Float64
    hi::Float64
    qlo::Float64
    qhi::Float64
end

const _ETA_GRID = sort!(unique(vcat(
    [0.0],
    10.0 .^ collect(range(-14.0, log10(0.15); length=100)),
    collect(range(0.001, ETA_LIMIT; length=480)),
)))

function _bisect_zero(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    for iteration in 1:90
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if fm == 0.0 || hi - lo <= 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = hi - ratio * (hi - lo)
    d = lo + ratio * (hi - lo)
    fc, fd = f(c), f(d)
    for iteration in 1:75
        hi - lo <= 3.0e-14 && break
        if fc < fd
            hi, d, fd = d, c, fc
            c = hi - ratio * (hi - lo)
            fc = f(c)
        else
            lo, c, fc = c, d, fd
            d = lo + ratio * (hi - lo)
            fd = f(d)
        end
    end
    return fc < fd ? (c, fc) : (d, fd)
end

# Locate intervals on which dP/drho > 0. Positive sampled minima are
# refined too, so a narrow subcritical loop need not cross a grid point.
function _geometry(w)
    grid = _ETA_GRID
    derivative = [_eta_eos(eta, w).D for eta in grid]
    all(isfinite, derivative) || return _Branch[]
    stationary = Float64[]
    f = eta -> _eta_eos(eta, w).D

    for i in 1:(length(grid) - 1)
        derivative[i] == 0.0 && push!(stationary, grid[i])
        if signbit(derivative[i]) != signbit(derivative[i + 1])
            push!(stationary, _bisect_zero(f, grid[i], grid[i + 1]))
        end
    end

    for i in 2:(length(grid) - 1)
        if derivative[i] > 0.0 &&
           derivative[i] <= derivative[i - 1] &&
           derivative[i] <= derivative[i + 1] &&
           derivative[i - 1] > 0.0 && derivative[i + 1] > 0.0
            location, value = _golden_minimum(f, grid[i - 1], grid[i + 1])
            if value < 0.0
                push!(stationary, _bisect_zero(f, grid[i - 1], location))
                push!(stationary, _bisect_zero(f, location, grid[i + 1]))
            elseif value == 0.0
                push!(stationary, location)
            end
        end
    end

    sort!(stationary)
    distinct = Float64[]
    for eta in stationary
        if 0.0 < eta < ETA_LIMIT &&
           (isempty(distinct) || eta - distinct[end] > 5.0e-12)
            push!(distinct, eta)
        end
    end

    boundaries = vcat([0.0], distinct, [ETA_LIMIT])
    branches = _Branch[]
    for i in 1:(length(boundaries) - 1)
        lo, hi = boundaries[i], boundaries[i + 1]
        if f(0.5 * (lo + hi)) > 0.0
            qlo, qhi = _eta_eos(lo, w).Q, _eta_eos(hi, w).Q
            if isfinite(qlo) && isfinite(qhi) && qhi > qlo
                push!(branches, _Branch(lo, hi, qlo, qhi))
            end
        end
    end
    return branches
end

function _root_on_branch(target, w, branch::_Branch, tolerance)
    branch.qlo <= target <= branch.qhi || return nothing
    lo, hi = branch.lo, branch.hi
    eta = lo == 0.0 ? clamp(target, lo, hi) : 0.5 * (lo + hi)
    lo < eta < hi || (eta = 0.5 * (lo + hi))

    for iteration in 1:110
        e = _eta_eos(eta, w)
        all(isfinite, (e.a, e.Q, e.D)) || return nothing
        residual = e.Q - target
        if abs(residual) <= tolerance && e.D > 0.0 && eta > 0.0
            Z = target / eta
            isfinite(Z) && Z > 0.0 || return nothing
            return (
                eta=eta, a=e.a, da=e.da, dda=e.dda,
                Z=Z, Z_eos=e.Z, Q=e.Q, D=e.D, iterations=iteration,
            )
        end
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        trial = eta - residual / e.D
        if !isfinite(trial) || !(lo < trial < hi) ||
           abs(trial - eta) > 0.8 * (hi - lo)
            trial = 0.5 * (lo + hi)
        end
        trial == eta && return nothing
        eta = trial
    end
    return nothing
end

function _roots(P, T, w, geometry)
    scale = w.gamma / (R * T)
    target = P * scale
    isfinite(target) && target > 0.0 || return NamedTuple[]
    tolerance = max(1.0e-6, 2.0e-10 * P) * scale
    result = NamedTuple[]
    for branch in geometry
        root = _root_on_branch(target, w, branch, tolerance)
        if root !== nothing &&
           (isempty(result) || abs(root.eta - result[end].eta) > 5.0e-12)
            push!(result, root)
        end
    end
    return result
end

_reduced_gibbs(root) = root.a + (root.Z - 1.0) - log(root.Z)

# For binary systems, a_y denotes the derivative along x=(y,1-y).
# This is equivalent to the unconstrained derivative combination in A.33.
# The optional sensitivities are at fixed T,P and support bubble Newton steps.
function _chemical(T, rho, x, model, w, root; jacobian=false)
    common = _reduced_gibbs(root)
    if length(x) == 1
        return (lnphi=[common], dlogp=[root.Z - 1.0], B=0.0)
    end

    xjet = [_Jet(x[1], 1.0, 0.0), _Jet(x[2], -1.0, 0.0)]
    wx = _prepare(T, xjet, model)
    ax = _alpha(rho * wx.gamma, wx)
    lnphi = [common + x[2] * ax.d, common - x[1] * ax.d]

    if !jacobian
        return (lnphi=lnphi, dlogp=zeros(2), B=0.0)
    end

    # s = log(rho). Polarization extracts a_sy from second derivatives.
    ass = root.eta * root.da + root.eta^2 * root.dda
    mixed = _alpha(_Jet(rho, rho, rho) * wx.gamma, wx)
    asy = 0.5 * (mixed.dd - ass - ax.dd)
    B = ax.dd - asy^2 / root.D
    sensitivity = [
        root.Z * (1.0 + x[2] * asy / root.D) - 1.0,
        root.Z * (1.0 - x[1] * asy / root.D) - 1.0,
    ]
    return (lnphi=lnphi, dlogp=sensitivity, B=B)
end

function _phase_info(T, P, x, model, w, geometry, phase; jacobian=false)
    roots = _roots(P, T, w, geometry)
    isempty(roots) && return nothing
    root = phase == :liquid ? roots[end] : roots[1]
    rho = root.eta / w.gamma
    chemical = _chemical(T, rho, x, model, w, root; jacobian=jacobian)
    all(isfinite, chemical.lnphi) || return nothing
    if jacobian && (!all(isfinite, chemical.dlogp) || !isfinite(chemical.B))
        return nothing
    end
    return (
        root=root, rho=rho, eta=root.eta, lnphi=chemical.lnphi,
        dlogp=chemical.dlogp, B=chemical.B, root_count=length(roots),
    )
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, mass_density_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), converged=false, message=message,
        packing_fraction=NaN, root_count=0, pressure_error_Pa=NaN,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous PC-SAFT state at fixed molar density. Density may
be zero. Return total Z, pressure in Pa, and residual Helmholtz energy in
J/mol. Mechanical instability does not invalidate a fixed-density EOS
evaluation; it is reported separately.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, model, unused = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    w = _prepare(T, composition, model)
    eta = rho * w.gamma
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below pi/(3*sqrt(2))"))

    e = _eta_eos(eta, w)
    P = rho * R * T * e.Z
    A = R * T * e.a
    good = all(isfinite, (P, e.Z, A, e.D))
    return (
        P_Pa=P, Z=e.Z, Ares_J_mol=A, converged=good,
        packing_fraction=eta,
        mechanically_stable=isfinite(e.D) && e.D > 0.0,
        dP_drho_Pa_m3_mol=R * T * e.D,
        message=good ? "ok" : "nonfinite EOS result",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve density and evaluate residual properties. phase is "stable",
"vapor", or "liquid". Sres_J_mol_K uses the fixed-density ideal-gas
reference represented by the public table. Sres_PT_J_mol_K uses the
same-T,P ideal-gas reference of Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, model, masses = _inputs(
        T_K, x, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    w = _prepare(T, composition, model)
    geometry = _geometry(w)
    roots = _roots(P, T, w, geometry)
    isempty(roots) &&
        return _state_failure(length(composition), "no converged mechanically stable density root")

    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        argmin([_reduced_gibbs(root) for root in roots])
    end
    root = roots[index]
    rho = root.eta / w.gamma
    chemical = _chemical(T, rho, composition, model, w, root)

    wt = _prepare(_Jet(T, 1.0, 0.0), composition, model)
    temperature_derivative = _alpha(rho * wt.gamma, wt).d
    A = R * T * root.a
    H = R * T * ((root.Z - 1.0) - T * temperature_derivative)
    S = -R * (root.a + T * temperature_derivative)
    Spt = S + R * log(root.Z)
    G = R * T * _reduced_gibbs(root)
    mass_density = rho * sum(composition .* masses) * 1.0e-3

    if !all(isfinite, (rho, root.Z, A, H, S, Spt, G, mass_density)) ||
       !all(isfinite, chemical.lnphi)
        return _state_failure(length(composition), "nonfinite thermodynamic property")
    end

    return (
        rho_mol_m3=rho, mass_density_kg_m3=mass_density, Z=root.Z,
        Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
        Sres_PT_J_mol_K=Spt, Gres_J_mol=G,
        lnphi=chemical.lnphi, converged=true, message="ok",
        packing_fraction=root.eta, root_count=length(roots),
        pressure_error_Pa=rho * R * T * root.Z_eos - P,
    )
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
        fugacity_residual_max=NaN, iterations=0,
    )
end

function _bubble_result(P, y, liquid, vapor, residual, iterations)
    return (
        P_Pa=P, y_vapor=y ./ sum(y),
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        converged=true, message="ok",
        fugacity_residual_max=residual, iterations=iterations,
    )
end

function _logistic(v)
    if v >= 0.0
        s = exp(-v)
        q = 1.0 + s
        return [1.0 / q, s / q], [-log1p(s), -v - log1p(s)]
    else
        s = exp(v)
        q = 1.0 + s
        return [s / q, 1.0 / q], [v - log1p(s), -log1p(s)]
    end
end

function _pure_trial(u, T, x, model, w, geometry, active)
    P = exp(u)
    isfinite(P) && P > 0.0 || return nothing
    liquid = _phase_info(T, P, x, model, w, geometry, :liquid)
    vapor = _phase_info(T, P, x, model, w, geometry, :vapor)
    liquid === nothing && return nothing
    vapor === nothing && return nothing
    liquid.eta - vapor.eta > 1.0e-6 || return nothing
    f = liquid.lnphi[active] - vapor.lnphi[active]
    isfinite(f) || return nothing
    return (u=u, P=P, liquid=liquid, vapor=vapor, f=f)
end

# A pure endpoint is treated as a saturation calculation of its active
# component; the absent component's parameters do not enter its EOS.
function _pure_bubble(T, x, model, w, geometry)
    length(geometry) >= 2 ||
        return _bubble_failure("no distinct liquid and vapor branches at this temperature")
    active = findfirst(v -> v > 0.0, x)
    scale = R * T / w.gamma
    lower_raw = max(geometry[1].qlo, geometry[end].qlo) * scale
    upper_raw = min(geometry[1].qhi, geometry[end].qhi) * scale
    upper_raw > max(0.0, lower_raw) ||
        return _bubble_failure("liquid and vapor pressure intervals do not overlap")

    width = upper_raw - max(0.0, lower_raw)
    upper = upper_raw - 1.0e-7 * width
    lower = lower_raw > 0.0 ?
            lower_raw + 1.0e-7 * width :
            max(upper * 1.0e-14, 1.0e-200)
    0.0 < lower < upper ||
        return _bubble_failure("unresolved saturation pressure interval")

    previous = nothing
    first_valid = nothing
    bracket = nothing
    for u in range(log(lower), log(upper); length=70)
        trial = _pure_trial(u, T, x, model, w, geometry, active)
        trial === nothing && continue
        first_valid === nothing && (first_valid = trial)
        if abs(trial.f) <= 1.0e-9
            return _bubble_result(trial.P, copy(x), trial.liquid,
                                  trial.vapor, abs(trial.f), 0)
        end
        if previous !== nothing && signbit(previous.f) != signbit(trial.f)
            bracket = (previous, trial)
            break
        end
        previous = trial
    end

    # Extend toward lower pressure when the first logarithmic grid lies
    # entirely above saturation. No empirical vapor-pressure correlation
    # or compound database is needed.
    if bracket === nothing && lower_raw <= 0.0 &&
       first_valid !== nothing && first_valid.f < 0.0
        old = first_valid
        u = old.u
        for iteration in 1:40
            u -= 8.0
            u > -650.0 || break
            trial = _pure_trial(u, T, x, model, w, geometry, active)
            trial === nothing && continue
            if abs(trial.f) <= 1.0e-9
                return _bubble_result(trial.P, copy(x), trial.liquid,
                                      trial.vapor, abs(trial.f), iteration)
            end
            if signbit(trial.f) != signbit(old.f)
                bracket = (trial, old)
                break
            end
            old = trial
        end
    end

    bracket === nothing &&
        return _bubble_failure("could not bracket pure-component saturation")

    low, high = bracket
    u = 0.5 * (low.u + high.u)
    for iteration in 1:100
        trial = _pure_trial(u, T, x, model, w, geometry, active)
        trial === nothing &&
            return _bubble_failure("density solve failed during saturation refinement")
        if abs(trial.f) <= 1.0e-9
            return _bubble_result(trial.P, copy(x), trial.liquid,
                                  trial.vapor, abs(trial.f), iteration)
        end
        if signbit(trial.f) == signbit(low.f)
            low = trial
        else
            high = trial
        end
        slope = trial.liquid.root.Z - trial.vapor.root.Z
        next_u = u - trial.f / slope
        if !isfinite(next_u) || !(low.u < next_u < high.u)
            next_u = 0.5 * (low.u + high.u)
        end
        next_u == u && break
        u = next_u
    end
    return _bubble_failure("pure-component saturation did not converge")
end

function _bubble_trial(u, v, T, x, model, liquid_w, liquid_geometry;
                       vapor_cache=nothing)
    isfinite(u) && isfinite(v) && abs(v) < 700.0 || return nothing
    P = exp(u)
    isfinite(P) && P > 0.0 || return nothing
    y, logy = _logistic(v)
    all(z -> z > 0.0, y) || return nothing

    liquid = _phase_info(T, P, x, model, liquid_w, liquid_geometry,
                         :liquid; jacobian=true)
    liquid === nothing && return nothing
    if vapor_cache === nothing
        vapor_w = _prepare(T, y, model)
        vapor_geometry = _geometry(vapor_w)
    else
        vapor_w, vapor_geometry = vapor_cache
    end
    vapor = _phase_info(T, P, y, model, vapor_w, vapor_geometry,
                        :vapor; jacobian=true)
    vapor === nothing && return nothing

    # Packing fraction is used here: molar-density ordering can reverse
    # for mixtures with very different chain lengths.
    liquid.eta - vapor.eta > 1.0e-7 || return nothing
    composition_gap = maximum(abs.(y .- x))
    if composition_gap < 1.0e-5 && liquid.root_count < 2
        return nothing
    end

    r1 = log(x[1]) + liquid.lnphi[1] - logy[1] - vapor.lnphi[1]
    r2 = log(x[2]) + liquid.lnphi[2] - logy[2] - vapor.lnphi[2]
    all(isfinite, (r1, r2)) || return nothing

    yproduct = y[1] * y[2]
    j11 = liquid.dlogp[1] - vapor.dlogp[1]
    j21 = liquid.dlogp[2] - vapor.dlogp[2]
    j12 = -y[2] - y[2] * vapor.B * yproduct
    j22 = y[1] + y[1] * vapor.B * yproduct
    all(isfinite, (j11, j12, j21, j22)) || return nothing

    return (
        u=u, v=v, P=P, y=y, liquid=liquid, vapor=vapor,
        r1=r1, r2=r2, norm=max(abs(r1), abs(r2)),
        merit=r1^2 + r2^2, J=(j11, j12, j21, j22),
    )
end

function _newton_direction(trial)
    a, b, c, d = trial.J
    scale = max(abs(a), abs(b), abs(c), abs(d), 1.0e-30)
    a, b, c, d = a / scale, b / scale, c / scale, d / scale
    r1, r2 = trial.r1 / scale, trial.r2 / scale
    determinant = a * d - b * c
    if abs(determinant) > 1.0e-12
        du = (-r1 * d + b * r2) / determinant
        dv = (c * r1 - a * r2) / determinant
    else
        ridge = 1.0e-6
        aa = a^2 + c^2 + ridge
        ab = a * b + c * d
        bb = b^2 + d^2 + ridge
        gu = a * r1 + c * r2
        gv = b * r1 + d * r2
        determinant = aa * bb - ab^2
        du = (-bb * gu + ab * gv) / determinant
        dv = (ab * gu - aa * gv) / determinant
    end
    factor = max(1.0, abs(du) / 2.0, abs(dv) / 4.0)
    return du / factor, dv / factor
end

function _bubble_newton(initial, T, x, model, w, geometry, ulo, uhi)
    trial = initial
    for iteration in 0:65
        if trial.norm <= 1.0e-8 &&
           trial.liquid.eta - trial.vapor.eta > 1.0e-6
            return _bubble_result(trial.P, trial.y, trial.liquid,
                                  trial.vapor, trial.norm, iteration)
        end

        du, dv = _newton_direction(trial)
        accepted = nothing
        for attempt in 1:2
            if attempt == 2
                a, b, c, d = trial.J
                gu = a * trial.r1 + c * trial.r2
                gv = b * trial.r1 + d * trial.r2
                scale = max(abs(gu), abs(gv), 1.0e-30)
                du, dv = -0.5 * gu / scale, -gv / scale
            end
            all(isfinite, (du, dv)) || continue
            damping = 1.0
            for line_iteration in 1:15
                u = trial.u + damping * du
                v = trial.v + damping * dv
                if ulo < u < uhi && abs(v) < 699.0
                    candidate = _bubble_trial(u, v, T, x, model, w, geometry)
                    if candidate !== nothing &&
                       candidate.merit < trial.merit * (1.0 - 1.0e-4 * damping)
                        accepted = candidate
                        break
                    end
                end
                damping *= 0.5
            end
            accepted !== nothing && break
        end
        accepted === nothing && return nothing
        trial = accepted
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. Uses only the supplied parameters and PC-SAFT. Pure endpoints
are supported with two-component input arrays. A missing or unresolved
two-phase solution returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model, masses = _inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two-component input arrays"))

    w = _prepare(T, x, model)
    geometry = _geometry(w)
    isempty(geometry) &&
        return _bubble_failure("no mechanically stable liquid density interval")
    if x[1] == 0.0 || x[2] == 0.0
        return _pure_bubble(T, x, model, w, geometry)
    end

    scale = R * T / w.gamma
    last_branch = geometry[end]
    lower_raw = last_branch.qlo * scale
    upper_raw = last_branch.qhi * scale
    lower = max(1.0e-6, scale * 1.0e-12,
                lower_raw + max(1.0e-6, abs(lower_raw) * 1.0e-8))
    upper = upper_raw * (1.0 - 1.0e-8)
    isfinite(lower) && isfinite(upper) && 0.0 < lower < upper ||
        return _bubble_failure("no usable liquid pressure interval")

    ulo, uhi = log(lower), log(upper)
    pressures = collect(range(ulo, uhi; length=27))
    for fraction in (1.0e-5, 1.0e-4, 1.0e-3, 0.003, 0.01,
                     0.03, 0.1, 0.3, 1.0, 3.0)
        P = scale * fraction
        lower < P < upper && push!(pressures, log(P))
    end
    sort!(pressures)
    unique!(pressures)

    vx = log(x[1]) - log(x[2])
    logits = [-12.0, -8.0, -4.0, -2.0, 0.0, 2.0, 4.0, 8.0, 12.0]
    append!(logits, [clamp(vx + offset, -690.0, 690.0)
                     for offset in (-6.0, -2.0, 0.0, 2.0, 6.0)])
    sort!(logits)
    unique!(logits)

    seeds = NamedTuple[]
    for v in logits
        y, unused = _logistic(v)
        vapor_w = _prepare(T, y, model)
        vapor_geometry = _geometry(vapor_w)
        isempty(vapor_geometry) && continue
        cache = (vapor_w, vapor_geometry)
        for u in pressures
            trial = _bubble_trial(u, v, T, x, model, w, geometry;
                                  vapor_cache=cache)
            trial !== nothing && push!(seeds, trial)
        end
    end

    # Liquid fugacities give additional ideal-vapor starting estimates.
    # These are initialization estimates, not a replacement EOS.
    for index in 1:4:length(pressures)
        u = pressures[index]
        liquid = _phase_info(T, exp(u), x, model, w, geometry, :liquid)
        liquid === nothing && continue
        f1 = u + log(x[1]) + liquid.lnphi[1]
        f2 = u + log(x[2]) + liquid.lnphi[2]
        maximum_f = max(f1, f2)
        guess_u = maximum_f + log(exp(f1 - maximum_f) + exp(f2 - maximum_f))
        guess_v = f1 - f2
        margin = 1.0e-8 * (uhi - ulo)
        guess_u = clamp(guess_u, ulo + margin, uhi - margin)
        guess_v = clamp(guess_v, -690.0, 690.0)
        trial = _bubble_trial(guess_u, guess_v, T, x, model, w, geometry)
        trial !== nothing && push!(seeds, trial)
    end

    isempty(seeds) &&
        return _bubble_failure("could not initialize distinct liquid and vapor phases")
    sort!(seeds; by=trial -> trial.merit)

    selected = NamedTuple[]
    for seed in seeds
        separated = all(old -> hypot(seed.u - old.u, seed.v - old.v) > 0.5,
                        selected)
        if separated
            push!(selected, seed)
            length(selected) >= 28 && break
        end
    end

    for seed in selected
        result = _bubble_newton(seed, T, x, model, w, geometry, ulo, uhi)
        result !== nothing && return result
    end
    return _bubble_failure("no distinct bubble point satisfied the convergence criteria")
end

end