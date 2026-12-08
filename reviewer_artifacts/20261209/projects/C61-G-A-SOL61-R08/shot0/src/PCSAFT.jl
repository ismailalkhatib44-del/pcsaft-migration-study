module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const PI = Float64(pi)
const ETA_MAX = PI / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)

# Full precision coefficients from Gross's supplied PERTPAR routine.
# B coefficients include the multipliers printed in that routine.
const A0 = (
    0.91056314451539, 0.63612814494991, 2.68613478913903,
    -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
)
const A1 = (
    -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
    -33.7469229297323
)
const A2 = (
    -0.09061483509767, 0.45278428063920, 0.59627007280101,
    -1.72418291311787, -4.13021125311661, 13.7766318697211,
    -8.67284703679646
)
const B0 = (
    0.72409469413165, 2.0 * 1.11913959304690,
    3.0 * -1.33419498282114, 4.0 * -5.25089420371162,
    5.0 * 5.37112827253230, 6.0 * 34.4252230677698,
    7.0 * -50.8003365888685
)
const B1 = (
    -0.57554980753450, 2.0 * 0.34975477607218,
    3.0 * 1.29752244631769, 4.0 * -4.30386791194303,
    5.0 * 38.5344528930499, 6.0 * -26.9710769414608,
    7.0 * -23.6010990650801
)
const B2 = (
    0.09768831158356, 2.0 * -0.12787874908050,
    3.0 * -3.05195205099107, 4.0 * 5.16051899359931,
    5.0 * -7.76088601041257, 6.0 * 15.6044623461691,
    7.0 * -4.23812936930675
)

# A numerical search mesh, independent of component identities and test cases.
const ETA_GRID = sort!(unique(vcat(
    [0.0],
    10.0 .^ collect(range(-13.0, log10(ETA_MAX); length=100)),
    collect(range(0.001, ETA_MAX; length=480))
)))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

struct Prepared
    T::Float64
    x::Vector{Float64}
    model::Model
    d::Vector{Float64}
    q::NTuple{4,Float64}
    mbar::Float64
    a::NTuple{7,Float64}
    b::NTuple{7,Float64}
    order1::Float64
    order2::Float64
    r12::Float64
    r23::Float64
    scale::Float64
end

function _positive(value, label)
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(values, label)
    v = Float64.(collect(values))
    v isa Vector ||
        throw(ArgumentError("$label must be a vector"))
    all(isfinite, v) ||
        throw(ArgumentError("$label must contain finite values"))
    return v
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature in K")
    mm = _vector(m, "m")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    xx = _vector(x, "composition")
    length(ss) == n && length(ee) == n && length(xx) == n ||
        throw(ArgumentError("all parameter and composition vectors must have equal lengths"))
    all(v -> v > 0.0, mm) &&
        all(v -> v > 0.0, ss) &&
        all(v -> v > 0.0, ee) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be positive"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ncomponents by ncomponents"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return t, xx, Model(mm, ss, ee, kk)
end

function _masses(values, n)
    masses = _vector(values, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar mass vector has the wrong length"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

function _prepare(T, x, model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    q = ntuple(j -> PI / 6.0 *
               sum(x[i] * model.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    b = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2.0
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1.0 - model.kij[i, j]) / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        order1 += weight * eij
        order2 += weight * eij^2
    end
    r12 = q[2] * q[3] / (q[1] * q[4])
    r23 = q[3]^3 / (q[1] * q[4]^2)
    scale = R * T * 1.0e30 / (NA * q[4])
    return Prepared(T, copy(x), model, d, q, mbar, a, b,
                    order1, order2, r12, r23, scale)
end

# Polynomial value and its first two derivatives, without negative powers.
function _poly(c, eta)
    value = c[7]
    first = 0.0
    second = 0.0
    for j in 6:-1:1
        second = second * eta + 2.0 * first
        first = first * eta + value
        value = value * eta + c[j]
    end
    return value, first, second
end

# Analytic pressure and derivative with respect to packing fraction.
# C1 is the reciprocal of the expression in the printed equation A.11.
function _pressure_eta(eta, p::Prepared)
    u = 1.0 - eta
    rhoA = eta / p.q[4]
    zhs = p.mbar * (
        eta / u + 3.0 * p.r12 * eta / u^2 +
        p.r23 * eta^2 * (3.0 - eta) / u^3
    )
    zhs_d = p.mbar * (
        1.0 / u^2 + 3.0 * p.r12 * (1.0 + eta) / u^3 +
        6.0 * p.r23 * eta / u^4
    )
    zchain = 0.0
    zchain_d = 0.0
    for i in eachindex(p.x)
        h = 0.5 * p.d[i] * p.q[3] / p.q[4]
        g = 1.0 / u + 3.0 * h * eta / u^2 +
            2.0 * h^2 * eta^2 / u^3
        gd = 1.0 / u^2 + 3.0 * h * (1.0 + eta) / u^3 +
             h^2 * (4.0 * eta + 2.0 * eta^2) / u^4
        gdd = 2.0 / u^3 + 6.0 * h * (2.0 + eta) / u^4 +
              4.0 * h^2 * (1.0 + 4.0 * eta + eta^2) / u^5
        weight = p.x[i] * (1.0 - p.model.m[i])
        zchain += weight * eta * gd / g
        zchain_d += weight *
            (gd / g + eta * (gdd / g - (gd / g)^2))
    end
    i1, i1d, i1dd = _poly(p.a, eta)
    i2, i2d, i2dd = _poly(p.b, eta)
    ed1 = i1 + eta * i1d
    ed2 = i2 + eta * i2d
    ed1d = 2.0 * i1d + eta * i1dd
    ed2d = 2.0 * i2d + eta * i2dd
    c1 = 1.0 / (
        1.0 + p.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - p.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )
    c2 = -c1^2 * (
        p.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - p.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u * (2.0 - eta))^3
    )
    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        p.mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / u^6 +
        (1.0 - p.mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
         480.0 * eta + 264.0) / (u * (2.0 - eta))^4
    )
    disp2 = c2 * eta * i2 + c1 * ed2
    disp2d = c3 * eta * i2 + 2.0 * c2 * ed2 + c1 * ed2d
    zd = -2.0 * PI * rhoA * p.order1 * ed1 -
         PI * rhoA * p.mbar * p.order2 * disp2
    zdd = -2.0 * PI * p.order1 / p.q[4] * (ed1 + eta * ed1d) -
          PI * p.mbar * p.order2 / p.q[4] * (disp2 + eta * disp2d)
    Z = 1.0 + zhs + zchain + zd
    Zd = zhs_d + zchain_d + zdd
    return (P=p.scale * eta * Z, Z=Z,
            dP=p.scale * (Z + eta * Zd))
end

# Four simultaneous first derivatives:
# 1 = derivative with respect to log(number density);
# 2 = derivative with respect to temperature at fixed number density;
# 3 and 4 = independent, unconstrained mole-fraction derivatives.
# This small forward differentiation implementation uses no dependencies.
struct Dual
    v::Float64
    d::NTuple{4,Float64}
end

Base.:+(a::Dual, b::Dual) =
    Dual(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4))
Base.:+(a::Dual, b::Real) = Dual(a.v + Float64(b), a.d)
Base.:+(a::Real, b::Dual) = b + a
Base.:-(a::Dual) = Dual(-a.v, ntuple(i -> -a.d[i], 4))
Base.:-(a::Dual, b::Dual) =
    Dual(a.v - b.v, ntuple(i -> a.d[i] - b.d[i], 4))
Base.:-(a::Dual, b::Real) = Dual(a.v - Float64(b), a.d)
Base.:-(a::Real, b::Dual) = (-b) + a
Base.:*(a::Dual, b::Dual) =
    Dual(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4))
Base.:*(a::Dual, b::Real) =
    Dual(a.v * Float64(b), ntuple(i -> a.d[i] * Float64(b), 4))
Base.:*(a::Real, b::Dual) = b * a
Base.:/(a::Dual, b::Dual) =
    Dual(a.v / b.v,
         ntuple(i -> (a.d[i] - (a.v / b.v) * b.d[i]) / b.v, 4))
Base.:/(a::Dual, b::Real) =
    Dual(a.v / Float64(b), ntuple(i -> a.d[i] / Float64(b), 4))
Base.:/(a::Real, b::Dual) =
    Dual(Float64(a) / b.v,
         ntuple(i -> -Float64(a) * b.d[i] / b.v^2, 4))
function Base.:^(a::Dual, n::Integer)
    n == 0 && return Dual(1.0, (0.0, 0.0, 0.0, 0.0))
    v = a.v^n
    factor = n * a.v^(n - 1)
    return Dual(v, ntuple(i -> factor * a.d[i], 4))
end
function Base.exp(a::Dual)
    v = exp(a.v)
    return Dual(v, ntuple(i -> v * a.d[i], 4))
end
Base.log(a::Dual) =
    Dual(log(a.v), ntuple(i -> a.d[i] / a.v, 4))
Base.log1p(a::Dual) =
    Dual(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), 4))

# Reduced residual Helmholtz energy Ares/(N k T).
# This expression is also well defined at zero number density.
function _ares(T, rhoA, x, model::Model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    q0 = PI / 6.0 * s0
    q1 = PI / 6.0 * s1
    q2 = PI / 6.0 * s2
    q3 = PI / 6.0 * s3
    eta = rhoA * q3
    u = 1.0 - eta
    r12 = q1 * q2 / (q0 * q3)
    r23 = q2^3 / (q0 * q3^2)
    ahs = 3.0 * r12 * eta / u + r23 * eta / u^2 +
          (r23 - 1.0) * log1p(-eta)
    ahc = s0 * ahs
    z2 = rhoA * q2
    for i in 1:n
        h = d[i] / 2.0
        gm1 = eta / u + 3.0 * h * z2 / u^2 +
              2.0 * (h * z2)^2 / u^3
        ahc += x[i] * (1.0 - model.m[i]) * log1p(gm1)
    end
    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    i1 = 0.0
    i2 = 0.0
    for j in 7:-1:1
        i1 = i1 * eta + A0[j] + f1 * A1[j] + f2 * A2[j]
        i2 = i2 * eta + B0[j] + f1 * B1[j] + f2 * B2[j]
    end
    c1 = 1.0 / (
        1.0 + s0 * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - s0) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2.0
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1.0 - model.kij[i, j]) / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        order1 += weight * eij
        order2 += weight * eij^2
    end
    adisp = -2.0 * PI * rhoA * i1 * order1 -
            PI * rhoA * s0 * c1 * i2 * order2
    return ahc + adisp
end

function _thermo(T, rho_mol, x, model)
    rhoA = rho_mol * NA * 1.0e-30
    td = Dual(T, (0.0, 1.0, 0.0, 0.0))
    rd = Dual(rhoA, (rhoA, 0.0, 0.0, 0.0))
    xd = [Dual(x[i], ntuple(j -> j == i + 2 ? 1.0 : 0.0, 4))
          for i in eachindex(x)]
    a = _ares(td, rd, xd, model)
    Z = 1.0 + a.d[1]
    Z > 0.0 && isfinite(Z) ||
        throw(DomainError(Z, "fugacity and caloric properties require positive Z"))
    cx = [a.d[i + 2] for i in eachindex(x)]
    weighted = sum(x[i] * cx[i] for i in eachindex(x))
    lnphi = [a.v + Z - 1.0 + cx[i] - weighted - log(Z)
             for i in eachindex(x)]
    Ares = R * T * a.v
    Hres = R * T * (-T * a.d[2] + Z - 1.0)
    # Public reference convention: entropy relative to the ideal gas at T,rho.
    Sres = R * (-T * a.d[2] - a.v)
    # Appendix A convention: entropy relative to the ideal gas at T,P.
    Sres_PT = Sres + R * log(Z)
    Gres_PT = R * T * (a.v + Z - 1.0 - log(Z))
    return (
        rho_mol_m3=rho_mol, Z=Z, Ares_J_mol=Ares,
        Hres_J_mol=Hres, Sres_J_mol_K=Sres,
        Sres_PT_J_mol_K=Sres_PT, Gres_PT_J_mol=Gres_PT,
        lnphi=lnphi, phi=exp.(lnphi),
        d_ares_reduced_dT_at_rho=a.d[2],
        P_calculated_Pa=rho_mol * R * T * Z
    )
end

function _spin_zero(p, lo, hi)
    fl = _pressure_eta(lo, p).dP
    for iteration in 1:80
        mid = (lo + hi) / 2.0
        fm = _pressure_eta(mid, p).dP
        if fm == 0.0 || hi - lo <= 2.0e-14 * max(1.0, abs(mid))
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

function _deduplicate(values)
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) ||
           abs(v - result[end]) > max(2.0e-13, 1.0e-9 * abs(v))
            push!(result, v)
        end
    end
    return result
end

function _spinodals(p)
    roots = Float64[]
    previous_eta = ETA_GRID[1]
    previous = _pressure_eta(previous_eta, p).dP
    for eta in ETA_GRID[2:end]
        derivative = _pressure_eta(eta, p).dP
        if isfinite(previous) && isfinite(derivative)
            if derivative == 0.0
                push!(roots, eta)
            elseif previous != 0.0 && signbit(previous) != signbit(derivative)
                push!(roots, _spin_zero(p, previous_eta, eta))
            end
        end
        previous_eta = eta
        previous = derivative
    end
    return _deduplicate(roots)
end

function _pressure_zero(p, P, lo, hi)
    flo = _pressure_eta(lo, p).P - P
    fhi = _pressure_eta(hi, p).P - P
    tolerance = 5.0e-12 * P + 1.0e-7
    lo > 0.0 && abs(flo) <= tolerance && return lo
    hi > 0.0 && abs(fhi) <= tolerance && return hi
    signbit(flo) != signbit(fhi) || return nothing
    ideal = P / p.scale
    eta = lo < ideal < hi ? ideal : (lo + hi) / 2.0
    best_eta = eta
    best_error = Inf
    for iteration in 1:110
        point = _pressure_eta(eta, p)
        f = point.P - P
        if !isfinite(f)
            eta = (lo + hi) / 2.0
            continue
        end
        if abs(f) < best_error
            best_eta = eta
            best_error = abs(f)
        end
        abs(f) <= tolerance && eta > 0.0 && return eta
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
            fhi = f
        end
        candidate = eta - f / point.dP
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2.0
        end
        if candidate == eta
            candidate = (lo + hi) / 2.0
            candidate == eta && break
        end
        eta = candidate
    end
    if best_eta > 0.0 && best_error <= max(1.0e-5, 2.0e-9 * P)
        return best_eta
    end
    return nothing
end

# Partition the isotherm at its spinodals, then solve each increasing interval.
function _density_roots(p, P, spins=nothing)
    sp = spins === nothing ? _spinodals(p) : spins
    boundaries = vcat([0.0], sp, [ETA_MAX])
    roots = Float64[]
    for j in 1:(length(boundaries) - 1)
        lo = boundaries[j]
        hi = boundaries[j + 1]
        mid = (lo + hi) / 2.0
        _pressure_eta(mid, p).dP >= 0.0 || continue
        lowpoint = _pressure_eta(lo, p)
        highpoint = _pressure_eta(hi, p)
        isfinite(lowpoint.P) && isfinite(highpoint.P) || continue
        tolerance = 5.0e-12 * P + 1.0e-7
        lowpoint.P <= P + tolerance && highpoint.P >= P - tolerance ||
            continue
        root = _pressure_zero(p, P, lo, hi)
        if root !== nothing
            point = _pressure_eta(root, p)
            if isfinite(point.P) && point.Z > 0.0 &&
               point.dP >= -1.0e-8 * p.scale
                push!(roots, root)
            end
        end
    end
    return _deduplicate(roots)
end

# Find the first increasing pressure crossing, stopping as soon as it is found.
# Splitting a detected turning interval prevents a vapor root being skipped
# when the endpoint of that interval lies beyond the pressure maximum.
function _vapor_root(p, P)
    previous_eta = ETA_GRID[1]
    previous = _pressure_eta(previous_eta, p)
    for eta in ETA_GRID[2:end]
        point = _pressure_eta(eta, p)
        edges = Float64[previous_eta, eta]
        if isfinite(previous.dP) && isfinite(point.dP) &&
           previous.dP != 0.0 && point.dP != 0.0 &&
           signbit(previous.dP) != signbit(point.dP)
            insert!(edges, 2, _spin_zero(p, previous_eta, eta))
        end
        for j in 1:(length(edges) - 1)
            lo, hi = edges[j], edges[j + 1]
            lp = _pressure_eta(lo, p)
            hp = _pressure_eta(hi, p)
            if lp.P <= P && hp.P >= P &&
               _pressure_eta((lo + hi) / 2.0, p).dP >= 0.0
                root = _pressure_zero(p, P, lo, hi)
                if root !== nothing && _pressure_eta(root, p).dP >= 0.0
                    return root
                end
            end
        end
        previous_eta = eta
        previous = point
    end
    roots = _density_roots(p, P)
    return isempty(roots) ? nothing : roots[1]
end

_rho_mol(eta, p) = eta / p.q[4] * 1.0e30 / NA

function _state_failure(n, reason)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, Gres_PT_J_mol=NaN,
        phi=fill(NaN, n), lnphi=fill(NaN, n),
        converged=false, reason=reason
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at specified molar density.
Zero density is allowed and gives the ideal-gas limit.
An EOS pressure below zero can occur at an imposed density; it is returned
as an EOS result, not used as a positive-pressure homogeneous state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _prepare(T, xx, model)
    rhoA = rho * NA * 1.0e-30
    eta = rhoA * p.q[4]
    isfinite(eta) && eta <= ETA_MAX ||
        throw(DomainError(rho, "density exceeds the hard-segment packing limit"))
    point = _pressure_eta(eta, p)
    a = _ares(T, rhoA, xx, model)
    ok = isfinite(point.P) && isfinite(point.Z) &&
         isfinite(a) && isfinite(point.dP)
    return (
        P_Pa=point.P, Z=point.Z, Ares_J_mol=R * T * a,
        dP_drho_Pa_m3_mol=point.dP * p.q[4] * NA * 1.0e-30,
        eta=eta, converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root.
"vapor" selects the least dense root; "liquid" selects the densest.
"stable" minimizes homogeneous residual Gibbs energy over those roots.

Sres_J_mol_K follows the supplied public reference convention at (T,rho).
Sres_PT_J_mol_K supplies Appendix A's entropy residual at (T,P).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure in Pa")
    masses = _masses(molar_mass_g_mol, length(xx))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\" or \"liquid\""))
    p = _prepare(T, xx, model)
    roots = _density_roots(p, P)
    isempty(roots) &&
        return _state_failure(length(xx), "no admissible density root found")
    eta = if ph == "vapor"
        roots[1]
    elseif ph == "liquid"
        roots[end]
    else
        energies = [
            _ares(T, root / p.q[4], xx, model) +
            _pressure_eta(root, p).Z - 1.0 -
            log(_pressure_eta(root, p).Z) for root in roots
        ]
        roots[argmin(energies)]
    end
    rho = _rho_mol(eta, p)
    properties = _thermo(T, rho, xx, model)
    residual = (properties.P_calculated_Pa - P) / P
    ok = isfinite(properties.Ares_J_mol) &&
         isfinite(properties.Hres_J_mol) &&
         isfinite(properties.Sres_J_mol_K) &&
         all(isfinite, properties.lnphi) &&
         abs(properties.P_calculated_Pa - P) <= max(1.0e-5, 2.0e-8 * P)
    ok || return _state_failure(length(xx), "density or thermodynamic evaluation failed")
    mass_density = rho * sum(xx[i] * masses[i] for i in eachindex(xx)) / 1000.0
    return merge(properties, (
        rho_mass_kg_m3=mass_density, P_Pa=P, eta=eta,
        pressure_residual=residual, density_roots_mol_m3=_rho_mol.(roots, Ref(p)),
        phase=ph, converged=true
    ))
end

# Stable logistic evaluation keeps both fractions positive even when the
# majority fraction rounds to one in floating-point arithmetic.
function _fractions(v)
    if v >= 0.0
        e = exp(-v)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(v)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_eval(u, v, liquid, spins)
    isfinite(u) && isfinite(v) && -700.0 < u < 700.0 && abs(v) < 740.0 ||
        return nothing
    P = exp(u)
    y = _fractions(v)
    all(z -> z > 0.0, y) || return nothing
    lr = _density_roots(liquid, P, spins)
    isempty(lr) && return nothing
    vapor = _prepare(liquid.T, y, liquid.model)
    ve = _vapor_root(vapor, P)
    ve === nothing && return nothing
    rhoL = _rho_mol(lr[end], liquid)
    rhoV = _rho_mol(ve, vapor)
    rhoL > rhoV * (1.0 + 1.0e-4) || return nothing
    L = _thermo(liquid.T, rhoL, liquid.x, liquid.model)
    V = _thermo(liquid.T, rhoV, y, liquid.model)
    r = ntuple(i -> log(liquid.x[i]) + L.lnphi[i] -
                   log(y[i]) - V.lnphi[i], 2)
    all(isfinite, r) || return nothing
    return (P=P, y=y, rhoL=rhoL, rhoV=rhoV, r=r)
end

function _bubble_column(u, v, axis, center, liquid, spins)
    h = 2.0e-4
    plus = axis == 1 ? _bubble_eval(u + h, v, liquid, spins) :
                      _bubble_eval(u, v + h, liquid, spins)
    minus = axis == 1 ? _bubble_eval(u - h, v, liquid, spins) :
                       _bubble_eval(u, v - h, liquid, spins)
    if plus !== nothing && minus !== nothing
        return ntuple(i -> (plus.r[i] - minus.r[i]) / (2.0 * h), 2)
    elseif plus !== nothing
        return ntuple(i -> (plus.r[i] - center.r[i]) / h, 2)
    elseif minus !== nothing
        return ntuple(i -> (center.r[i] - minus.r[i]) / h, 2)
    end
    return nothing
end

function _bubble_search_step(u, v, du, dv, center, liquid, spins)
    oldnorm = center.r[1]^2 + center.r[2]^2
    alpha = 1.0
    for backtrack in 1:14
        unew = u + alpha * du
        vnew = v + alpha * dv
        trial = _bubble_eval(unew, vnew, liquid, spins)
        if trial !== nothing
            newnorm = trial.r[1]^2 + trial.r[2]^2
            if newnorm < oldnorm * (1.0 - 1.0e-4 * alpha) ||
               max(abs(trial.r[1]), abs(trial.r[2])) < 2.0e-9
                return (u=unew, v=vnew, value=trial)
            end
        end
        alpha *= 0.5
    end
    return nothing
end

function _bubble_newton(u, v, liquid, spins)
    center = _bubble_eval(u, v, liquid, spins)
    center === nothing && return nothing
    for iteration in 1:55
        error = max(abs(center.r[1]), abs(center.r[2]))
        if error < 2.0e-9
            return merge(center, (iterations=iteration,))
        end
        col1 = _bubble_column(u, v, 1, center, liquid, spins)
        col2 = _bubble_column(u, v, 2, center, liquid, spins)
        (col1 === nothing || col2 === nothing) && return nothing
        j11, j21 = col1
        j12, j22 = col2
        determinant = j11 * j22 - j12 * j21
        r1, r2 = center.r
        step = nothing
        if isfinite(determinant) && abs(determinant) > 1.0e-12
            du = (-j22 * r1 + j12 * r2) / determinant
            dv = (j21 * r1 - j11 * r2) / determinant
            if isfinite(du) && isfinite(dv)
                factor = min(1.0, 1.5 / max(abs(du), 1.0e-30),
                             3.0 / max(abs(dv), 1.0e-30))
                step = _bubble_search_step(u, v, du * factor, dv * factor,
                                           center, liquid, spins)
            end
        end
        if step === nothing
            gu = j11 * r1 + j21 * r2
            gv = j12 * r1 + j22 * r2
            magnitude = max(abs(gu), abs(gv), 1.0e-30)
            step = _bubble_search_step(u, v, -0.4 * gu / magnitude,
                                       -0.4 * gv / magnitude,
                                       center, liquid, spins)
        end
        step === nothing && return nothing
        u, v, center = step.u, step.v, step.value
    end
    return nothing
end

function _saturation_eval(P, liquid, spins, active)
    roots = _density_roots(liquid, P, spins)
    length(roots) >= 2 || return nothing
    rhoL = _rho_mol(roots[end], liquid)
    rhoV = _rho_mol(roots[1], liquid)
    rhoL > rhoV * (1.0 + 1.0e-4) || return nothing
    L = _thermo(liquid.T, rhoL, liquid.x, liquid.model)
    V = _thermo(liquid.T, rhoV, liquid.x, liquid.model)
    delta = L.lnphi[active] - V.lnphi[active]
    isfinite(delta) || return nothing
    return (P=P, y=copy(liquid.x), rhoL=rhoL, rhoV=rhoV,
            r=(delta, delta))
end

function _pure_bubble(liquid, spins, active)
    length(spins) >= 2 || return nothing
    pressures = [_pressure_eta(e, liquid).P for e in spins]
    upper = maximum(pressures)
    lower = max(0.0, minimum(pressures))
    upper > lower && upper > 0.0 || return nothing
    loP = max(upper * 1.0e-12, lower + (upper - lower) * 1.0e-9)
    hiP = upper - (upper - lower) * 1.0e-9
    hiP > loP || return nothing
    candidates = sort!(unique(vcat(
        exp.(collect(range(log(loP), log(hiP); length=100))),
        collect(range(loP, hiP; length=80))
    )))
    previous = nothing
    for P in candidates
        current = _saturation_eval(P, liquid, spins, active)
        current === nothing && continue
        if abs(current.r[1]) < 2.0e-9
            return merge(current, (iterations=0,))
        end
        if previous !== nothing &&
           signbit(previous.r[1]) != signbit(current.r[1])
            lo, hi = log(previous.P), log(current.P)
            flo = previous.r[1]
            for iteration in 1:110
                mid = (lo + hi) / 2.0
                trial = _saturation_eval(exp(mid), liquid, spins, active)
                trial === nothing && return nothing
                f = trial.r[1]
                if abs(f) < 2.0e-9
                    return merge(trial, (iterations=iteration,))
                end
                if signbit(f) == signbit(flo)
                    lo = mid
                    flo = f
                else
                    hi = mid
                end
            end
            return nothing
        end
        previous = current
    end
    return nothing
end

function _bubble_failure(reason)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, reason=reason
    )
end

function _bubble_result(result, T, x, model, masses)
    y = result.y / sum(result.y)
    L = _thermo(T, result.rhoL, x, model)
    V = _thermo(T, result.rhoV, y, model)
    pressure_error = max(abs(L.P_calculated_Pa - result.P),
                         abs(V.P_calculated_Pa - result.P))
    fugacity_error = 0.0
    for i in eachindex(x)
        if x[i] > 0.0
            fugacity_error = max(fugacity_error,
                abs(log(x[i]) + L.lnphi[i] - log(y[i]) - V.lnphi[i]))
        end
    end
    ok = result.rhoL > result.rhoV * (1.0 + 1.0e-4) &&
         pressure_error <= max(1.0e-5, 2.0e-8 * result.P) &&
         fugacity_error < 1.0e-8
    ok || return _bubble_failure("final pressure or fugacity verification failed")
    return (
        P_Pa=result.P, y_vapor=y,
        rho_liquid_mol_m3=result.rhoL,
        rho_vapor_mol_m3=result.rhoV,
        rho_liquid_mass_kg_m3=result.rhoL *
            sum(x[i] * masses[i] for i in eachindex(x)) / 1000.0,
        rho_vapor_mass_kg_m3=result.rhoV *
            sum(y[i] * masses[i] for i in eachindex(y)) / 1000.0,
        lnphi_liquid=L.lnphi, lnphi_vapor=V.lnphi,
        pressure_residual=pressure_error / result.P,
        fugacity_log_residual=fugacity_error,
        iterations=result.iterations, converged=true
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point, using equality of both component fugacities.
Pressure and vapor composition are solved in logarithmic coordinates with
a damped Newton method and parameter-based multiple starting points.
Pure endpoints use a scalar saturation calculation.
Failure to find a distinct liquid/vapor equilibrium returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires a two-component parameter set"))
    masses = _masses(molar_mass_g_mol, 2)
    liquid = _prepare(T, x, model)
    spins = _spinodals(liquid)
    if x[1] == 0.0 || x[2] == 0.0
        active = x[1] == 0.0 ? 2 : 1
        result = _pure_bubble(liquid, spins, active)
        result === nothing &&
            return _bubble_failure("no distinct pure-endpoint saturation found")
        return _bubble_result(result, T, x, model, masses)
    end

    seeds = Tuple{Float64,Float64}[]
    # A liquid fugacity at a trial pressure supplies an ideal-vapor estimate.
    # This is computed from the current parameters, not a saturation table.
    minspinP = isempty(spins) ? 0.0 :
               minimum(_pressure_eta(e, liquid).P for e in spins)
    for fraction in (1.0e-5, 1.0e-3, 0.02)
        probeP = max(liquid.scale * fraction,
                     minspinP + liquid.scale * fraction)
        probeP > 0.0 && isfinite(probeP) || continue
        roots = _density_roots(liquid, probeP, spins)
        isempty(roots) && continue
        roots[end] > 0.06 || continue
        L = _thermo(T, _rho_mol(roots[end], liquid), x, model)
        w1 = log(x[1]) + L.lnphi[1]
        w2 = log(x[2]) + L.lnphi[2]
        high = max(w1, w2)
        u = log(probeP) + high + log(exp(w1 - high) + exp(w2 - high))
        v = w1 - w2
        if isfinite(u) && isfinite(v)
            push!(seeds, (u, v))
        end
    end

    vx = log(x[1]) - log(x[2])
    vguess = clamp(vx - 4.0 *
        (model.m[1] * model.epsilon[1] -
         model.m[2] * model.epsilon[2]) / T, -700.0, 700.0)
    fractions = (0.02, 0.06, 0.006, 0.15, 0.002, 0.35,
                 0.0005, 0.7, 0.0001, 1.0e-5, 1.0e-6)
    logscale = log(liquid.scale)
    for fraction in fractions
        push!(seeds, (logscale + log(fraction), vguess))
    end
    for v in (log(19.0), -log(19.0), 0.0, vx)
        for fraction in fractions
            push!(seeds, (logscale + log(fraction), v))
        end
    end
    for (u, v) in seeds
        result = _bubble_newton(u, v, liquid, spins)
        if result !== nothing
            checked = _bubble_result(result, T, x, model, masses)
            checked.converged && return checked
        end
    end
    return _bubble_failure("no distinct liquid/vapor bubble point converged")
end

end