module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

# Gross and Sadowski (2001), Table 1; polynomial indices are 0:6.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

# A small forward-mode scalar differentiates the implemented Helmholtz
# function. Directions are density, temperature, x1, and x2. Composition
# derivatives are independent derivatives before applying the projection
# in Eq. A.33; their inputs must not be normalized inside differentiation.
struct Jet <: Number
    v::Float64
    d::NTuple{4,Float64}
end

Jet(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0))
_seed(v::Real, k::Int) =
    Jet(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, 4))

_value(x::Real) = Float64(x)
_value(x::Jet) = x.v

Base.zero(::Jet) = Jet(0.0)
Base.zero(::Type{Jet}) = Jet(0.0)
Base.one(::Jet) = Jet(1.0)
Base.one(::Type{Jet}) = Jet(1.0)

Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4))
Base.:+(a::Jet, b::Real) = a + Jet(b)
Base.:+(a::Real, b::Jet) = Jet(a) + b
Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.d[i], 4))
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a - Jet(b)
Base.:-(a::Real, b::Jet) = Jet(a) - b
Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4))
Base.:*(a::Jet, b::Real) = a * Jet(b)
Base.:*(a::Real, b::Jet) = Jet(a) * b

function Base.:/(a::Jet, b::Jet)
    v = a.v / b.v
    return Jet(v, ntuple(i -> (a.d[i] - v * b.d[i]) / b.v, 4))
end
Base.:/(a::Jet, b::Real) = a / Jet(b)
Base.:/(a::Real, b::Jet) = Jet(a) / b
Base.inv(a::Jet) = Jet(1.0) / a

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    v = a.v ^ n
    factor = n * a.v ^ (n - 1)
    return Jet(v, ntuple(i -> factor * a.d[i], 4))
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, ntuple(i -> v * a.d[i], 4))
end
Base.log(a::Jet) =
    Jet(log(a.v), ntuple(i -> a.d[i] / a.v, 4))
Base.log1p(a::Jet) =
    Jet(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), 4))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    w1::Matrix{Float64}
    w2::Matrix{Float64}
end

function Model(m::Vector{Float64}, sigma::Vector{Float64},
               epsilon::Vector{Float64}, kij::Matrix{Float64})
    n = length(m)
    w1 = zeros(n, n)
    w2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
        w1[i, j] = m[i] * m[j] * eij * sij^3
        w2[i, j] = m[i] * m[j] * eij^2 * sij^3
    end
    all(isfinite, w1) && all(isfinite, w2) ||
        throw(ArgumentError("Parameters overflow the Float64 mixing rules."))
    return Model(m, sigma, epsilon, kij, w1, w2)
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector."))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers."))
    result = Float64.(collect(v))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers."))
    return result
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number."))
    value = Float64(v)
    isfinite(value) && value > 0.0 ||
        throw(ArgumentError("$name must be finite and positive."))
    return value
end

function _parameters(x, m, sigma, epsilon, kij)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    xv = _vector(x, "x")
    n = length(mv)
    n in (1, 2) ||
        throw(ArgumentError("Only one- and two-component systems are supported."))
    length(sv) == n && length(ev) == n && length(xv) == n ||
        throw(ArgumentError("All parameter and composition vectors must have the same length."))
    all(z -> z > 0.0, mv) ||
        throw(ArgumentError("Every segment number must be positive."))
    all(z -> z > 0.0, sv) ||
        throw(ArgumentError("Every segment diameter must be positive."))
    all(z -> z > 0.0, ev) ||
        throw(ArgumentError("Every epsilon/k parameter must be positive."))
    all(z -> z >= 0.0, xv) ||
        throw(ArgumentError("Composition entries cannot be negative."))
    scale = maximum(xv)
    scale > 0.0 ||
        throw(ArgumentError("At least one composition entry must be positive."))
    xv ./= scale
    xv ./= sum(xv)

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix."))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)."))
    all(z -> z isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers."))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite numbers."))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("The diagonal of kij must be zero."))
        kv[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; atol=1.0e-12, rtol=0.0) ||
                throw(ArgumentError("kij must be symmetric."))
            mean_value = 0.5 * (kv[i, j] + kv[j, i])
            kv[i, j] = mean_value
            kv[j, i] = mean_value
        end
    end
    return xv, Model(mv, sv, ev, kv)
end

function _masses(mass, n)
    values = _vector(mass, "molar_mass_g_mol")
    length(values) == n ||
        throw(ArgumentError("The molar-mass vector has the wrong length."))
    all(z -> z > 0.0, values) ||
        throw(ArgumentError("Every molar mass must be positive."))
    return values
end

# Quantities constant during a density search. This same routine accepts
# differentiated T and x when evaluating caloric and chemical properties.
function _context(T, x, model::Model)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in eachindex(model.m)]
    q0 = zero(T)
    q1 = zero(T)
    q2 = zero(T)
    q3 = zero(T)
    mix1 = zero(T)
    mix2 = zero(T)
    strength = zero(T)
    for i in eachindex(model.m)
        xm = x[i] * model.m[i]
        q0 = q0 + xm
        q1 = q1 + xm * d[i]
        q2 = q2 + xm * d[i]^2
        q3 = q3 + xm * d[i]^3
        strength = strength + xm * model.epsilon[i] / T
        for j in eachindex(model.m)
            mix1 = mix1 + x[i] * x[j] * model.w1[i, j]
            mix2 = mix2 + x[i] * x[j] * model.w2[i, j]
        end
    end
    f1 = (q0 - 1.0) / q0
    f2 = f1 * (q0 - 2.0) / q0
    ac = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    return (
        T=T, x=x, model=model, d=d, mbar=q0,
        alpha=(pi / 6.0) * NUMBER_DENSITY_FACTOR * q3,
        ratio2=q2 / q3,
        shape12=q1 * q2 / (q0 * q3),
        shape222=q2^3 / (q0 * q3^2),
        ac=ac, bc=bc, mix1=mix1 / T, mix2=mix2 / T^2,
        strength=strength
    )
end

# A.4-A.19 and A.24-A.31. Hard-sphere expressions have been rearranged
# using moment ratios, removing removable singularities at zero density.
function _eval(ctx, rho)
    eta = ctx.alpha * rho
    eta_value = _value(eta)
    isfinite(eta_value) && 0.0 <= eta_value < ETA_MAX ||
        throw(DomainError(eta_value,
            "Packing fraction must be nonnegative and below pi/(3sqrt(2))."))
    s = 1.0 - eta
    s2 = s^2
    s3 = s^3
    s4 = s^4
    zeta2 = eta * ctx.ratio2

    ahs = 3.0 * ctx.shape12 * eta / s +
          ctx.shape222 * eta / s2 +
          (ctx.shape222 - 1.0) * log1p(-eta)
    zhs = eta / s +
          3.0 * ctx.shape12 * eta / s2 +
          ctx.shape222 * eta^2 * (3.0 - eta) / s3
    ahc = ctx.mbar * ahs
    zhc = ctx.mbar * zhs

    for i in eachindex(ctx.model.m)
        h = 0.5 * ctx.d[i]
        gm1 = eta / s + h * 3.0 * zeta2 / s2 +
              h^2 * 2.0 * zeta2^2 / s3
        g = 1.0 + gm1
        rho_dg = eta / s2 +
                 h * (3.0 * zeta2 / s2 + 6.0 * zeta2 * eta / s3) +
                 h^2 * (4.0 * zeta2^2 / s3 +
                        6.0 * zeta2^2 * eta / s4)
        chain_weight = ctx.x[i] * (ctx.model.m[i] - 1.0)
        ahc = ahc - chain_weight * log1p(gm1)
        zhc = zhc - chain_weight * rho_dg / g
    end

    I1 = ctx.ac[7]
    I2 = ctx.bc[7]
    D1 = 7.0 * ctx.ac[7]
    D2 = 7.0 * ctx.bc[7]
    for j in 5:-1:0
        I1 = I1 * eta + ctx.ac[j + 1]
        I2 = I2 * eta + ctx.bc[j + 1]
        D1 = D1 * eta + (j + 1.0) * ctx.ac[j + 1]
        D2 = D2 * eta + (j + 1.0) * ctx.bc[j + 1]
    end

    cden = 1.0 +
        ctx.mbar * (8.0 * eta - 2.0 * eta^2) / s4 +
        (1.0 - ctx.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (s2 * (2.0 - eta)^2)
    _value(cden) > 0.0 ||
        throw(DomainError(_value(cden), "The dispersion compressibility denominator is nonpositive."))
    C1 = inv(cden)
    C2 = -C1^2 * (
        ctx.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / s^5 +
        (1.0 - ctx.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (s3 * (2.0 - eta)^3)
    )
    number_density = rho * NUMBER_DENSITY_FACTOR
    adisp = -2.0 * pi * number_density * I1 * ctx.mix1 -
             pi * number_density * ctx.mbar * C1 * I2 * ctx.mix2
    zdisp = -2.0 * pi * number_density * D1 * ctx.mix1 -
             pi * number_density * ctx.mbar *
             (C1 * D2 + C2 * eta * I2) * ctx.mix2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

function _thermo(T::Float64, rho::Float64, x::Vector{Float64}, model::Model)
    Td = _seed(T, 2)
    rd = _seed(rho, 1)
    xd = [_seed(x[i], i + 2) for i in eachindex(x)]
    e = _eval(_context(Td, xd, model), rd)
    a = e.a
    Z = e.Z.v
    Z > 0.0 ||
        throw(DomainError(Z, "Fugacity and Gibbs energy require positive Z."))
    projection = 0.0
    for i in eachindex(x)
        projection += x[i] * a.d[i + 2]
    end
    lnphi = [
        a.v + Z - 1.0 + a.d[i + 2] - projection - log(Z)
        for i in eachindex(x)
    ]
    return (
        a=a.v, Z=Z, a_T=a.d[2], a_rho=a.d[1],
        lnphi=lnphi,
        dPdrho=R * T * (Z + rho * e.Z.d[1])
    )
end

# Pressure and its analytic derivative with respect to packing fraction.
function _eta_point(ctx, eta::Float64)
    rho = _seed(eta, 1) / ctx.alpha
    e = _eval(ctx, rho)
    P = rho * R * ctx.T * e.Z
    return P.v, P.d[1]
end

function _turning_point(ctx, lo, hi, slope_lo)
    for iteration in 1:65
        mid = 0.5 * (lo + hi)
        _, slope = _eta_point(ctx, mid)
        slope == 0.0 && return mid
        if signbit(slope) == signbit(slope_lo)
            lo = mid
            slope_lo = slope
        else
            hi = mid
        end
        hi - lo <= 2.0e-13 * max(abs(mid), 1.0e-5) && break
    end
    return 0.5 * (lo + hi)
end

# Both a logarithmic dilute grid and a dense grid are used. Sign-change
# brackets are retained in addition to spinodal intervals.
function _curve(ctx)
    upper = ETA_MAX * (1.0 - 1.0e-9)
    grid = sort!(unique(vcat(
        [0.0],
        exp.(range(log(1.0e-14), log(0.025); length=110)),
        collect(range(0.025, upper; length=600))
    )))
    pressures = Vector{Float64}(undef, length(grid))
    slopes = similar(pressures)
    for i in eachindex(grid)
        pressures[i], slopes[i] = _eta_point(ctx, grid[i])
    end
    spinodals = Float64[]
    for i in 2:length(grid)
        a = slopes[i - 1]
        b = slopes[i]
        if isfinite(a) && isfinite(b)
            if a != 0.0 && b != 0.0 && signbit(a) != signbit(b)
                push!(spinodals, _turning_point(ctx, grid[i - 1], grid[i], a))
            elseif b == 0.0
                push!(spinodals, grid[i])
            end
        end
    end
    return (grid=grid, pressures=pressures, slopes=slopes,
            spinodals=sort!(unique(spinodals)))
end

function _solve_pressure(ctx, target, lo, hi)
    plo, _ = _eta_point(ctx, lo)
    phi, _ = _eta_point(ctx, hi)
    flo = plo - target
    fhi = phi - target
    tolerance = max(1.0e-280, 2.0e-11 * target)
    abs(flo) <= tolerance && lo > 0.0 && return lo, true
    abs(fhi) <= tolerance && return hi, true
    signbit(flo) != signbit(fhi) || return NaN, false

    ideal_eta = target * ctx.alpha / (R * ctx.T)
    eta = lo < ideal_eta < hi ? ideal_eta : 0.5 * (lo + hi)
    for iteration in 1:130
        pressure, slope = _eta_point(ctx, eta)
        f = pressure - target
        isfinite(f) || return NaN, false
        abs(f) <= tolerance && return eta, true
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
            fhi = f
        end
        candidate = slope != 0.0 && isfinite(slope) ? eta - f / slope : NaN
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = 0.5 * (lo + hi)
        end
        candidate == eta && return eta, abs(f) <= 5.0e-9 * target
        eta = candidate
    end
    pressure, _ = _eta_point(ctx, eta)
    return eta, abs(pressure - target) <= 5.0e-9 * target
end

function _density_roots(ctx, target::Float64, curve=nothing)
    c = curve === nothing ? _curve(ctx) : curve
    candidates = Float64[]

    function bracket(lo, hi, plo, phi)
        fl = plo - target
        fh = phi - target
        isfinite(fl) && isfinite(fh) || return
        if fl == 0.0 && lo > 0.0
            push!(candidates, lo)
        elseif fh == 0.0
            push!(candidates, hi)
        elseif signbit(fl) != signbit(fh)
            any(z -> lo <= z <= hi, candidates) && return
            eta, ok = _solve_pressure(ctx, target, lo, hi)
            ok && isfinite(eta) && eta > 0.0 && push!(candidates, eta)
        end
        return
    end

    cuts = vcat([0.0], c.spinodals, [c.grid[end]])
    for i in 2:length(cuts)
        plo, _ = _eta_point(ctx, cuts[i - 1])
        phi, _ = _eta_point(ctx, cuts[i])
        bracket(cuts[i - 1], cuts[i], plo, phi)
    end
    for i in 2:length(c.grid)
        bracket(c.grid[i - 1], c.grid[i],
                c.pressures[i - 1], c.pressures[i])
    end

    sort!(candidates)
    roots = NamedTuple[]
    previous = -Inf
    for eta in candidates
        if isfinite(previous) &&
           abs(eta - previous) <= 5.0e-10 * max(abs(eta), abs(previous), 1.0e-30)
            continue
        end
        previous = eta
        pressure, slope = _eta_point(ctx, eta)
        rho = eta / ctx.alpha
        e = _eval(ctx, rho)
        if slope > 0.0 && e.Z > 0.0 &&
           isfinite(e.a) && isfinite(e.Z) &&
           abs(pressure - target) <= max(1.0e-280, 5.0e-9 * target)
            push!(roots, (
                eta=eta, rho=rho, a=e.a, Z=e.Z,
                g=e.a + e.Z - 1.0 - log(e.Z),
                dPdrho=slope * ctx.alpha
            ))
        end
    end
    return roots
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Ures_J_mol=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), dP_drho=NaN,
        converged=false, message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at a supplied molar density.
The external units are K, mol/m³, Pa, and J/mol; sigma_A is in angstrom.
Zero density is accepted and returns the ideal-gas limiting values.
A fixed-density point may have negative pressure or be mechanically unstable.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number."))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative."))
    xn, model = _parameters(x, m, sigma_A, epsilon_K, kij)
    e = _eval(_context(T, xn, model), rho)
    P = rho * R * T * e.Z
    A = R * T * e.a
    good = isfinite(P) && isfinite(e.Z) && isfinite(A)
    return (P_Pa=P, Z=e.Z, Ares_J_mol=A,
            packing_fraction=e.eta, converged=good,
            message=good ? "" : "Nonfinite EOS result.")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find mechanically stable homogeneous density roots. "vapor" chooses the
least dense root, "liquid" the most dense root, and "stable" the root with
minimum molar Gibbs energy at the supplied composition.

Sres_J_mol_K is the residual entropy at equal T and density, matching the
supplied public reference. Sres_TP_J_mol_K additionally supplies the residual
entropy relative to an ideal gas at equal T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xn, model = _parameters(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xn))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\"."))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\"."))

    roots = _density_roots(_context(T, xn, model), P)
    isempty(roots) &&
        return _state_failure(length(xn),
            "No mechanically stable density root converged within the packing limit.")
    index = branch == "vapor" ? 1 :
            branch == "liquid" ? length(roots) :
            argmin([root.g for root in roots])
    rho = roots[index].rho
    th = _thermo(T, rho, xn, model)
    A = R * T * th.a
    U = -R * T^2 * th.a_T
    H = U + R * T * (th.Z - 1.0)
    S_TV = R * (-T * th.a_T - th.a)
    S_TP = S_TV + R * log(th.Z)
    G = R * T * (th.a + th.Z - 1.0 - log(th.Z))
    good = all(isfinite, (rho, th.Z, A, U, H, S_TV, S_TP, G)) &&
           all(isfinite, th.lnphi)
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xn .* mass) / 1000.0,
        Z=th.Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=S_TV, Sres_TP_J_mol_K=S_TP,
        Ures_J_mol=U, Gres_J_mol=G,
        lnphi=th.lnphi, dP_drho=th.dPdrho,
        converged=good,
        message=good ? "" : "Nonfinite thermodynamic derivative."
    )
end

function _coexist_difference(ctx, P, curve)
    roots = _density_roots(ctx, P, curve)
    length(roots) >= 2 || return nothing
    vapor = roots[1]
    liquid = roots[end]
    liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing
    return (delta=liquid.g - vapor.g, liquid=liquid, vapor=vapor)
end

_sat_result(logP, q) = (
    P=exp(logP), rhol=q.liquid.rho, rhov=q.vapor.rho,
    residual=abs(q.delta)
)

# Pure coexistence is obtained from EOS spinodals and equality of Gibbs
# energies, rather than a vapor-pressure correlation or parameter table.
function _pure_saturation(ctx)
    curve = _curve(ctx)
    length(curve.spinodals) >= 2 || return nothing
    pmax, _ = _eta_point(ctx, curve.spinodals[1])
    pmin, _ = _eta_point(ctx, curve.spinodals[2])
    isfinite(pmax) && pmax > 0.0 || return nothing
    positive_min = max(pmin, 0.0)
    pmax > positive_min || return nothing
    width = pmax - positive_min
    upper = pmax - 1.0e-6 * width
    lower = pmin > 0.0 ?
        pmin + 1.0e-6 * width :
        max(1.0e-250, pmax * exp(-min(600.0, 40.0 + 8.0 * ctx.strength)))
    0.0 < lower < upper || return nothing
    loglo = log(lower)
    loghi = log(upper)
    qlo = _coexist_difference(ctx, lower, curve)
    qhi = _coexist_difference(ctx, upper, curve)
    tolerance = 2.0e-10

    qlo !== nothing && abs(qlo.delta) <= tolerance &&
        return _sat_result(loglo, qlo)
    qhi !== nothing && abs(qhi.delta) <= tolerance &&
        return _sat_result(loghi, qhi)

    if qlo === nothing || qhi === nothing ||
       signbit(qlo.delta) == signbit(qhi.delta)
        found = false
        previous_log = NaN
        previous_q = nothing
        for lp in range(loghi, loglo; length=100)
            q = _coexist_difference(ctx, exp(lp), curve)
            q === nothing && continue
            abs(q.delta) <= tolerance && return _sat_result(lp, q)
            if previous_q !== nothing &&
               signbit(previous_q.delta) != signbit(q.delta)
                loglo = lp
                qlo = q
                loghi = previous_log
                qhi = previous_q
                found = true
                break
            end
            previous_log = lp
            previous_q = q
        end
        found || return nothing
    end

    for iteration in 1:100
        lp = 0.5 * (loglo + loghi)
        q = _coexist_difference(ctx, exp(lp), curve)
        q === nothing && return nothing
        abs(q.delta) <= tolerance && return _sat_result(lp, q)
        if signbit(q.delta) == signbit(qlo.delta)
            loglo = lp
            qlo = q
        else
            loghi = lp
            qhi = q
        end
    end
    return nothing
end

function _single_model(model, i)
    return Model([model.m[i]], [model.sigma[i]],
                 [model.epsilon[i]], zeros(1, 1))
end

# EOS-derived starting pressures. Above a component's coexistence range,
# extrapolate a colder EOS saturation point using its latent enthalpy.
# These estimates only initialize the nonlinear solve.
function _estimated_log_vapor_pressure(T, model, i)
    single = _single_model(model, i)
    x = [1.0]
    for k in 0:8
        trial_T = T * 0.8^k
        sat = _pure_saturation(_context(trial_T, x, single))
        sat === nothing && continue
        k == 0 && return log(sat.P)
        l = _thermo(trial_T, sat.rhol, x, single)
        v = _thermo(trial_T, sat.rhov, x, single)
        latent = R * trial_T *
            (-trial_T * (v.a_T - l.a_T) + v.Z - l.Z)
        estimate = log(sat.P) +
            max(latent, 0.0) / R * (1.0 / trial_T - 1.0 / T)
        return clamp(estimate, -600.0, 600.0)
    end
    ctx = _context(T, x, single)
    return clamp(log(R * T * 0.05 / ctx.alpha), -600.0, 600.0)
end

function _binary_composition(t)
    if t >= 0.0
        e = exp(-t)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(t)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _logadd(a, b)
    high = max(a, b)
    return high + log1p(exp(min(a, b) - high))
end

_residual_norm(r) = max(abs(r[1]), abs(r[2]))

function _bubble_eval(T, logP, t, x, model, liquid_ctx, liquid_curve)
    isfinite(logP) && isfinite(t) &&
        abs(logP) < 700.0 && abs(t) < 700.0 || return nothing
    P = exp(logP)
    y = _binary_composition(t)
    all(z -> z > 0.0, y) || return nothing

    lr = _density_roots(liquid_ctx, P, liquid_curve)
    isempty(lr) && return nothing
    liquid = lr[end]
    if length(liquid_curve.spinodals) >= 2 &&
       liquid.eta <= liquid_curve.spinodals[end]
        return nothing
    end

    vapor_ctx = _context(T, y, model)
    vapor_curve = _curve(vapor_ctx)
    vr = _density_roots(vapor_ctx, P, vapor_curve)
    isempty(vr) && return nothing
    vapor = vr[1]
    if length(vapor_curve.spinodals) >= 2 &&
       vapor.eta >= vapor_curve.spinodals[1]
        return nothing
    end
    liquid.rho > vapor.rho * (1.0 + 1.0e-8) || return nothing

    l = _thermo(T, liquid.rho, x, model)
    v = _thermo(T, vapor.rho, y, model)
    lw1 = log(x[1]) + l.lnphi[1] - v.lnphi[1]
    lw2 = log(x[2]) + l.lnphi[2] - v.lnphi[2]
    residual = (lw1 - log(y[1]), lw2 - log(y[2]))
    all(isfinite, residual) || return nothing
    return (
        P=P, y=y, rhol=liquid.rho, rhov=vapor.rho,
        r=residual, logweights=(lw1, lw2)
    )
end

function _bubble_newton(T, start, x, model, liquid_ctx, liquid_curve)
    q = [start[1], start[2]]
    for iteration in 1:65
        e = _bubble_eval(T, q[1], q[2], x, model, liquid_ctx, liquid_curve)
        e === nothing && return nothing
        merit = _residual_norm(e.r)
        if merit <= 2.0e-9
            log_ratio = log(e.rhol / e.rhov)
            separation = maximum(abs.(e.y .- x))
            # Reject the equal-phase solution, including an approach to it
            # that is too close to resolve as a distinct bubble point.
            if log_ratio > 1.0e-5 &&
               !(separation < 1.0e-7 && log_ratio < 1.0e-3)
                return e
            end
            return nothing
        end

        J = zeros(2, 2)
        jacobian_ok = true
        for j in 1:2
            column_ok = false
            h = 1.0e-4
            for attempt in 1:5
                dp = j == 1 ? h : 0.0
                dt = j == 2 ? h : 0.0
                plus = _bubble_eval(T, q[1] + dp, q[2] + dt,
                                   x, model, liquid_ctx, liquid_curve)
                minus = _bubble_eval(T, q[1] - dp, q[2] - dt,
                                    x, model, liquid_ctx, liquid_curve)
                if plus !== nothing && minus !== nothing
                    for i in 1:2
                        J[i, j] = (plus.r[i] - minus.r[i]) / (2.0 * h)
                    end
                    column_ok = true
                elseif plus !== nothing
                    for i in 1:2
                        J[i, j] = (plus.r[i] - e.r[i]) / h
                    end
                    column_ok = true
                elseif minus !== nothing
                    for i in 1:2
                        J[i, j] = (e.r[i] - minus.r[i]) / h
                    end
                    column_ok = true
                end
                column_ok && break
                h *= 0.1
            end
            if !column_ok
                jacobian_ok = false
                break
            end
        end

        det = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        newton_ok = jacobian_ok && isfinite(det) && abs(det) > 1.0e-14
        if newton_ok
            stepP = (-e.r[1] * J[2, 2] + J[1, 2] * e.r[2]) / det
            stepY = (J[2, 1] * e.r[1] - J[1, 1] * e.r[2]) / det
        else
            stepP = _logadd(e.logweights[1], e.logweights[2])
            stepY = e.logweights[1] - e.logweights[2] - q[2]
        end
        stepP = clamp(stepP, -2.0, 2.0)
        stepY = clamp(stepY, -4.0, 4.0)
        accepted = false
        for k in 0:16
            damping = 2.0^(-k)
            nextP = q[1] + damping * stepP
            nextY = q[2] + damping * stepY
            trial = _bubble_eval(T, nextP, nextY, x, model,
                                 liquid_ctx, liquid_curve)
            if trial !== nothing &&
               _residual_norm(trial.r) < merit * (1.0 - 1.0e-4 * damping)
                q[1] = nextP
                q[2] = nextY
                accepted = true
                break
            end
        end

        if !accepted && newton_ok
            stepP = clamp(_logadd(e.logweights[1], e.logweights[2]), -1.0, 1.0)
            stepY = clamp(e.logweights[1] - e.logweights[2] - q[2], -2.0, 2.0)
            for k in 0:14
                damping = 2.0^(-k)
                nextP = q[1] + damping * stepP
                nextY = q[2] + damping * stepY
                trial = _bubble_eval(T, nextP, nextY, x, model,
                                     liquid_ctx, liquid_curve)
                if trial !== nothing && _residual_norm(trial.r) < merit
                    q[1] = nextP
                    q[2] = nextY
                    accepted = true
                    break
                end
            end
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(x, message)
    return (
        P_Pa=NaN, y_vapor=copy(x),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        fugacity_residual_max=NaN,
        converged=false, message=message
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary liquid bubble point using equality of component
fugacities. Pure endpoints use pure-fluid coexistence. Successful results
have mechanically stable, distinct liquid and vapor densities. Failure to
find a solution is reported with converged=false; it does not prove that
no equilibrium exists.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, model = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components; pure endpoints are allowed."))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        active = x[1] > 0.0 ? 1 : 2
        single = _single_model(model, active)
        sat = _pure_saturation(_context(T, [1.0], single))
        sat === nothing &&
            return _bubble_failure(x, "Pure endpoint coexistence did not converge.")
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rhol, rho_vapor_mol_m3=sat.rhov,
            fugacity_residual_max=sat.residual,
            converged=true, message=""
        )
    end

    liquid_ctx = _context(T, x, model)
    liquid_curve = _curve(liquid_ctx)
    lp1 = _estimated_log_vapor_pressure(T, model, 1)
    lp2 = _estimated_log_vapor_pressure(T, model, 2)
    weight1 = log(x[1]) + lp1
    weight2 = log(x[2]) + lp2
    lp0 = _logadd(weight1, weight2)
    t0 = weight1 - weight2

    starts = Tuple{Float64,Float64}[]
    for factor in (1.0, 0.5, 2.0, 0.2, 5.0, 0.05, 20.0, 0.01, 100.0)
        push!(starts, (lp0 + log(factor), t0))
    end
    for t in (log(x[1]) - log(x[2]), 0.0, -3.0, 3.0)
        for factor in (0.5, 1.0, 2.0)
            push!(starts, (lp0 + log(factor), t))
        end
    end

    for start in starts
        result = _bubble_newton(T, start, x, model, liquid_ctx, liquid_curve)
        result === nothing && continue
        y = result.y ./ sum(result.y)
        return (
            P_Pa=result.P, y_vapor=y,
            rho_liquid_mol_m3=result.rhol,
            rho_vapor_mol_m3=result.rhov,
            fugacity_residual_max=_residual_norm(result.r),
            converged=true, message=""
        )
    end
    return _bubble_failure(x,
        "No distinct liquid/vapor solution converged from the EOS-based starts.")
end

end