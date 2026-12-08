module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_CAP = ETA_MAX * (1.0 - 1.0e-10)

# Extended-precision coefficients supplied in Gross's Fortran source.
# Each tuple contains the three chain-length coefficients for one power.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

# The integer multipliers in the original source are applied exactly once.
const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

# A scalar second-order forward derivative. d2 is the second derivative,
# not its Taylor coefficient. No numerical differentiation is used for
# homogeneous thermodynamic properties.
struct D2 <: Number
    v::Float64
    d1::Float64
    d2::Float64
end

D2(v::Real) = D2(Float64(v), 0.0, 0.0)
Base.zero(::Type{D2}) = D2(0.0)
Base.zero(::D2) = D2(0.0)
Base.one(::Type{D2}) = D2(1.0)
Base.one(::D2) = D2(1.0)

Base.:+(a::D2, b::D2) = D2(a.v + b.v, a.d1 + b.d1, a.d2 + b.d2)
Base.:+(a::D2, b::Real) = D2(a.v + b, a.d1, a.d2)
Base.:+(a::Real, b::D2) = b + a
Base.:-(a::D2) = D2(-a.v, -a.d1, -a.d2)
Base.:-(a::D2, b::D2) = a + (-b)
Base.:-(a::D2, b::Real) = a + (-b)
Base.:-(a::Real, b::D2) = a + (-b)

Base.:*(a::D2, b::D2) = D2(
    a.v * b.v,
    a.d1 * b.v + a.v * b.d1,
    a.d2 * b.v + 2.0 * a.d1 * b.d1 + a.v * b.d2,
)
Base.:*(a::D2, b::Real) = D2(a.v * b, a.d1 * b, a.d2 * b)
Base.:*(a::Real, b::D2) = b * a

function Base.inv(a::D2)
    iv = inv(a.v)
    return D2(iv, -a.d1 * iv^2, 2.0 * a.d1^2 * iv^3 - a.d2 * iv^2)
end

Base.:/(a::D2, b::D2) = a * inv(b)
Base.:/(a::D2, b::Real) = D2(a.v / b, a.d1 / b, a.d2 / b)
Base.:/(a::Real, b::D2) = a * inv(b)

function Base.:^(a::D2, n::Integer)
    n == 0 && return D2(1.0)
    n == 1 && return a
    v = a.v^n
    first = n * a.v^(n - 1)
    second = n * (n - 1) * a.v^(n - 2)
    return D2(v, first * a.d1, first * a.d2 + second * a.d1^2)
end

function Base.exp(a::D2)
    v = exp(a.v)
    return D2(v, v * a.d1, v * (a.d2 + a.d1^2))
end

function Base.log(a::D2)
    return D2(log(a.v), a.d1 / a.v, a.d2 / a.v - (a.d1 / a.v)^2)
end

function Base.log1p(a::D2)
    den = 1.0 + a.v
    return D2(log1p(a.v), a.d1 / den, a.d2 / den - (a.d1 / den)^2)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    z = Float64[Float64(t) for t in v]
    all(isfinite, z) || throw(ArgumentError("$name must contain finite real values"))
    return z
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    f = Float64(v)
    (isfinite(f) && f > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return f
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("all parameter vectors must match composition length"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("energy parameters must be nonnegative"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            mean_k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = mean_k
            kk[j, i] = mean_k
        end
    end
    return t, xx, Model(mm, ss, ee, kk)
end

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n || throw(ArgumentError("molar mass vector has incorrect length"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("molar masses must be positive"))
    return mm
end

# T and x may contain derivative numbers. Composition is intentionally
# NOT normalized here: chemical potentials require unconstrained partials.
function _prepare(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in 1:n]
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    c = ntuple(j -> (pi / 6.0) *
               sum(x[i] * model.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = ntuple(j -> AP[j][1] + f1 * AP[j][2] + f2 * AP[j][3], 7)
    b = ntuple(j -> BP[j][1] + f1 * BP[j][2] + f2 * BP[j][3], 7)
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sigma_ij = 0.5 * (model.sigma[i] + model.sigma[j])
        eij_T = sqrt(model.epsilon[i] * model.epsilon[j]) *
                (1.0 - model.kij[i, j]) / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigma_ij^3
        s1 += weight * eij_T
        s2 += weight * eij_T^2
    end
    w = [x[i] * (1.0 - model.m[i]) for i in 1:n]
    return (; d, c, mbar, a, b, s1, s2, w)
end

# Dimensionless residual molar Helmholtz energy a = Ares/(R*T).
# rho is the number density in inverse cubic angstroms.
function _ares(rho, q)
    c0, c1, c2, c3 = q.c
    eta = rho * c3
    h = 1.0 - eta
    z2 = rho * c2

    # Algebraic form of A.6 with all removable rho=0 singularities removed.
    hs = 3.0 * (c1 / c0) * c2 * rho / h +
         (c2 / c0) * (c2 / c3) * c2 * rho / h^2 +
         ((c2 / c0) * (c2 / c3)^2 - 1.0) * log1p(-eta)
    hc = q.mbar * hs
    for i in eachindex(q.d)
        contact = q.d[i] / 2.0
        gminus1 = eta / h + 3.0 * contact * z2 / h^2 +
                  2.0 * (contact * z2)^2 / h^3
        hc += q.w[i] * log1p(gminus1)
    end

    i1 = q.a[7]
    i2 = q.b[7]
    for j in 6:-1:1
        i1 = i1 * eta + q.a[j]
        i2 = i2 * eta + q.b[j]
    end

    # Corrected A.11: the entire bracket is inverted.
    cfac = inv(1.0 + q.mbar * (8.0 * eta - 2.0 * eta^2) / h^4 +
               (1.0 - q.mbar) *
               (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
               (h * (2.0 - eta))^2)
    disp = -pi * rho * (2.0 * i1 * q.s1 + q.mbar * cfac * i2 * q.s2)
    return hc + disp
end

# Pressure in units R*T/(NA*1e-30*c3), and its eta derivative.
function _curve(q, eta::Float64)
    a = _ares(D2(eta / q.c[4], 1.0 / q.c[4], 0.0), q)
    z = 1.0 + eta * a.d1
    dp = 1.0 + 2.0 * eta * a.d1 + eta^2 * a.d2
    return (p=eta * z, dp=dp, Z=z, a=a.v)
end

_scale(q, T) = R * T / (NUMBER_DENSITY_FACTOR * q.c[4])

const ROOT_GRID = sort!(unique(vcat(
    [0.0],
    exp.(collect(range(log(1.0e-14), log(0.12), length=180))),
    collect(range(0.0005, ETA_CAP, length=900)),
)))

# Locate extrema first, so a pressure root close to a spinodal is not
# lost merely because two pressure crossings occur in one sampling cell.
function _stationary(q)
    out = Float64[0.0]
    left = ROOT_GRID[1]
    dl = _curve(q, left).dp
    for right in ROOT_GRID[2:end]
        dr = _curve(q, right).dp
        if isfinite(dl) && isfinite(dr)
            if dr == 0.0
                right - out[end] > 1.0e-11 && push!(out, right)
            elseif dl != 0.0 && signbit(dl) != signbit(dr)
                lo, hi, flo = left, right, dl
                for iteration in 1:70
                    mid = (lo + hi) / 2.0
                    fm = _curve(q, mid).dp
                    if fm == 0.0
                        lo = mid
                        hi = mid
                        break
                    elseif signbit(fm) == signbit(flo)
                        lo = mid
                        flo = fm
                    else
                        hi = mid
                    end
                    hi - lo <= 2.0e-14 * max(mid, 0.01) && break
                end
                root = (lo + hi) / 2.0
                root - out[end] > 1.0e-11 && push!(out, root)
            end
        end
        left, dl = right, dr
    end
    ETA_CAP - out[end] > 1.0e-11 && push!(out, ETA_CAP)
    return out
end

function _eta_root(q, target, lo, hi)
    eta = clamp(target, lo, hi)
    (eta <= lo || eta >= hi) && (eta = (lo + hi) / 2.0)
    for iteration in 1:140
        c = _curve(q, eta)
        f = c.p - target
        tolerance = max(2.0e-12 * abs(target), 2.0e-14 * eta, 1.0e-290)
        abs(f) <= tolerance && return eta
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        candidate = eta - f / c.dp
        if !(isfinite(candidate) && lo < candidate < hi)
            candidate = (lo + hi) / 2.0
        end
        if candidate == eta || hi - lo <= 4.0 * eps(Float64) * max(eta, 1.0e-290)
            best = (lo + hi) / 2.0
            cb = _curve(q, best)
            return abs(cb.p - target) <=
                   max(2.0e-10 * target, 5.0e-13 * best, 1.0e-290) ? best : NaN
        end
        eta = candidate
    end
    return NaN
end

function _density_roots(q, T, P, bounds=_stationary(q))
    target = P / _scale(q, T)
    roots = Float64[]
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        _curve(q, (lo + hi) / 2.0).dp > 0.0 || continue
        plo, phi = _curve(q, lo).p, _curve(q, hi).p
        if isfinite(plo) && isfinite(phi) && plo <= target <= phi
            root = _eta_root(q, target, lo, hi)
            if isfinite(root) && root > 0.0
                c = _curve(q, root)
                if c.dp > 0.0 && c.Z > 0.0 &&
                   (isempty(roots) || abs(root - roots[end]) > 1.0e-11)
                    push!(roots, root)
                end
            end
        end
    end
    return roots
end

function _basic(T, rho, x, model, q=_prepare(T, x, model))
    aj = _ares(D2(rho, 1.0, 0.0), q)
    zres = rho * aj.d1
    z = 1.0 + zres
    dp = 1.0 + 2.0 * rho * aj.d1 + rho^2 * aj.d2
    n = length(x)
    if n == 1
        mu = [aj.v + zres]
    else
        ax = Vector{Float64}(undef, n)
        for k in 1:n
            xd = [D2(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
            ax[k] = _ares(rho, _prepare(T, xd, model)).d1
        end
        projection = sum(x[i] * ax[i] for i in 1:n)
        mu = [aj.v + zres + ax[i] - projection for i in 1:n]
    end
    return (a=aj.v, Z=z, dp=dp, mu=mu, eta=rho * q.c[4])
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at a specified nonnegative molar density.
Returns pressure in Pa, total compressibility factor, residual Helmholtz
energy in J/mol, convergence, and mechanical-stability information.
The zero-density limit is included.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    q = _prepare(T, xx, model)
    eta = rho * NUMBER_DENSITY_FACTOR * q.c[4]
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    c = _curve(q, eta)
    pressure = rho * R * T * c.Z
    energy = R * T * c.a
    ok = all(isfinite, (pressure, c.Z, energy, c.dp))
    return (
        P_Pa=pressure, Z=c.Z, Ares_J_mol=energy,
        converged=ok, eta=eta,
        mechanically_stable=c.dp > 0.0,
        dP_drho_J_mol=R * T * c.dp,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density root for "vapor", highest-density root for
"liquid", or lowest residual Gibbs energy among mechanically stable roots
at the supplied composition for "stable".

Sres_J_mol_K uses the fixed-density ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K adds R*log(Z), as in paper equation A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    q = _prepare(T, xx, model)
    roots = _density_roots(q, T, P)
    isempty(roots) && return _state_failure(length(xx),
        "No mechanically stable pressure root was resolved below close packing.")

    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        argmin([begin
            c = _curve(q, e)
            c.a + c.Z - 1.0 - log(c.Z)
        end for e in roots])
    end

    eta = roots[index]
    rho_number = eta / q.c[4]
    rho = rho_number / NUMBER_DENSITY_FACTOR
    b = _basic(T, rho_number, xx, model, q)
    if !(isfinite(b.Z) && b.Z > 0.0)
        return _state_failure(length(xx), "The selected root has invalid compressibility.")
    end
    at = _ares(rho_number, _prepare(D2(T, 1.0, 0.0), xx, model)).d1
    ares = R * T * b.a
    ures = -R * T^2 * at
    hres = ures + R * T * (b.Z - 1.0)
    srho = -R * (b.a + T * at)
    stp = srho + R * log(b.Z)
    gres = R * T * (b.a + b.Z - 1.0 - log(b.Z))
    lnphi = b.mu .- log(b.Z)
    calculated = rho * R * T * b.Z
    residual = calculated - P
    ok = all(isfinite, (rho, b.Z, ares, hres, srho, stp, gres)) &&
         all(isfinite, lnphi) && b.dp > 0.0 &&
         abs(residual) <= max(1.0e-7, 2.0e-8 * P)

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* masses) / 1000.0,
        Z=b.Z, Ares_J_mol=ares, Hres_J_mol=hres,
        Sres_J_mol_K=srho, Sres_TP_J_mol_K=stp,
        Ures_J_mol=ures, Gres_J_mol=gres,
        lnphi=lnphi, converged=ok, eta=eta,
        P_calculated_Pa=calculated, pressure_residual_Pa=residual,
        mechanically_stable=b.dp > 0.0, root_count=length(roots),
        message=ok ? "Converged" : "Selected root failed the final residual check.",
    )
end

# Pure saturation supplies physical initial estimates for binary VLE.
function _pure_model(model, i)
    return Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1))
end

function _saturation_pair(q, T, P, bounds)
    roots = _density_roots(q, T, P, bounds)
    length(roots) >= 2 || return nothing
    ev, el = first(roots), last(roots)
    el > 1.001 * ev || return nothing
    cv, cl = _curve(q, ev), _curve(q, el)
    (cv.Z > 0.0 && cl.Z > 0.0) || return nothing
    gv = cv.a + cv.Z - 1.0 - log(cv.Z)
    gl = cl.a + cl.Z - 1.0 - log(cl.Z)
    return (
        P=P, delta=gl - gv,
        rho_v=ev / q.c[4], rho_l=el / q.c[4],
        eta_v=ev, eta_l=el,
    )
end

function _pure_saturation(T, model, i)
    pm = _pure_model(model, i)
    q = _prepare(T, [1.0], pm)
    bounds = _stationary(q)
    length(bounds) >= 4 || return nothing
    scale = _scale(q, T)
    pmax = _curve(q, bounds[2]).p * scale
    pmin = max(0.0, _curve(q, bounds[end - 1]).p * scale)
    (isfinite(pmax) && isfinite(pmin) && pmax > pmin) || return nothing

    gap = pmax - pmin
    hi = pmax - 1.0e-9 * gap
    lo = pmin > 0.0 ? pmin + 1.0e-9 * gap : pmax * 1.0e-16
    (0.0 < lo < hi) || return nothing
    left = _saturation_pair(q, T, lo, bounds)
    right = _saturation_pair(q, T, hi, bounds)

    if left === nothing || right === nothing ||
       signbit(left.delta) == signbit(right.delta)
        points = sort!(unique(vcat(
            exp.(collect(range(log(lo), log(hi), length=64))),
            collect(range(lo, hi, length=64)),
        )))
        previous = nothing
        found = false
        for pressure in points
            current = _saturation_pair(q, T, pressure, bounds)
            current === nothing && continue
            abs(current.delta) < 1.0e-10 && return current
            if previous !== nothing &&
               signbit(previous.delta) != signbit(current.delta)
                left, right = previous, current
                found = true
                break
            end
            previous = current
        end
        found || return nothing
    end

    abs(left.delta) < 1.0e-10 && return left
    abs(right.delta) < 1.0e-10 && return right
    for iteration in 1:100
        pressure = exp((log(left.P) + log(right.P)) / 2.0)
        mid = _saturation_pair(q, T, pressure, bounds)
        mid === nothing && return nothing
        abs(mid.delta) < 1.0e-10 && return mid
        if signbit(mid.delta) == signbit(left.delta)
            left = mid
        else
            right = mid
        end
        if abs(log(right.P / left.P)) < 1.0e-12
            return abs(mid.delta) < 1.0e-7 ? mid : nothing
        end
    end
    return nothing
end

# This form retains the minor mole fraction when the major one rounds to 1.
function _binary_composition(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_values(T, x, model, ql, u)
    all(isfinite, u) || return nothing
    (-700.0 < u[1] < 700.0 && -700.0 < u[2] < 700.0 &&
     abs(u[3]) < 700.0) || return nothing
    rl, rv = exp(u[1]), exp(u[2])
    rl > 1.0001 * rv || return nothing
    y = _binary_composition(u[3])
    qv = _prepare(T, y, model)
    (0.0 < rl * ql.c[4] < ETA_CAP &&
     0.0 < rv * qv.c[4] < ETA_CAP) || return nothing

    liquid = _basic(T, rl, x, model, ql)
    vapor = _basic(T, rv, y, model, qv)
    ratio = exp((u[1] - u[2]) / 2.0)
    f = [
        ratio * liquid.Z - vapor.Z / ratio,
        u[1] - u[2] + log(x[1]) - log(y[1]) + liquid.mu[1] - vapor.mu[1],
        u[1] - u[2] + log(x[2]) - log(y[2]) + liquid.mu[2] - vapor.mu[2],
    ]
    all(isfinite, f) || return nothing
    return (; f, rl, rv, y, liquid, vapor, qv)
end

# Damped Newton with a numerical Jacobian is used only for coexistence.
# Thermodynamic functions inside the residual retain analytic AD derivatives.
function _newton_coexistence(f, initial)
    u = copy(initial)
    fu = f(u)
    fu === nothing && return nothing
    for iteration in 1:90
        maximum(abs.(fu)) < 2.0e-9 && return u
        jac = Matrix{Float64}(undef, 3, 3)
        for j in 1:3
            h = 1.0e-5 * max(1.0, abs(u[j]))
            completed = false
            for reduction in 1:10
                up, um = copy(u), copy(u)
                up[j] += h
                um[j] -= h
                fp, fm = f(up), f(um)
                if fp !== nothing && fm !== nothing
                    jac[:, j] = (fp - fm) / (2.0 * h)
                    completed = true
                    break
                elseif fp !== nothing
                    jac[:, j] = (fp - fu) / h
                    completed = true
                    break
                elseif fm !== nothing
                    jac[:, j] = (fu - fm) / h
                    completed = true
                    break
                end
                h *= 0.5
            end
            completed || return nothing
        end
        all(isfinite, jac) || return nothing
        merit = sum(abs2, fu)
        accepted = false
        for damping in (0.0, 1.0e-8, 1.0e-5, 1.0e-2, 1.0)
            delta = try
                if damping == 0.0
                    -(jac \ fu)
                else
                    jt = transpose(jac)
                    reg = damping * max(sum(abs2, jac), 1.0)
                    -((jt * jac + reg * I) \ (jt * fu))
                end
            catch err
                if err isa LinearAlgebra.SingularException ||
                   err isa LinearAlgebra.LAPACKException
                    continue
                end
                rethrow()
            end
            all(isfinite, delta) || continue
            fraction = min(
                1.0,
                2.0 / max(abs(delta[1]), abs(delta[2]), 1.0e-100),
                4.0 / max(abs(delta[3]), 1.0e-100),
            )
            delta .*= fraction
            alpha = 1.0
            for backtrack in 1:24
                candidate = u + alpha * delta
                fc = f(candidate)
                if fc !== nothing &&
                   sum(abs2, fc) < merit * (1.0 - 1.0e-4 * alpha)
                    u, fu = candidate, fc
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return maximum(abs.(fu)) < 2.0e-9 ? u : nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
    )
end

function _accept_bubble(T, x, model, ql, bounds_l, u)
    v = _bubble_values(T, x, model, ql, u)
    v === nothing && return nothing
    v.rl > 1.001 * v.rv || return nothing
    (v.liquid.Z > 0.0 && v.vapor.Z > 0.0 &&
     v.liquid.dp > 0.0 && v.vapor.dp > 0.0) || return nothing
    pl = KB * T * 1.0e30 * v.rl * v.liquid.Z
    pv = KB * T * 1.0e30 * v.rv * v.vapor.Z
    P = (pl + pv) / 2.0
    (isfinite(P) && P > 0.0 &&
     abs(pl - pv) <= max(1.0e-7, 1.0e-7 * P)) || return nothing

    # Verify that the candidate is the liquid/vapor branch pair requested.
    roots_l = _density_roots(ql, T, P, bounds_l)
    roots_v = _density_roots(v.qv, T, P)
    (isempty(roots_l) || isempty(roots_v)) && return nothing
    rl = last(roots_l) / ql.c[4]
    rv = first(roots_v) / v.qv.c[4]
    (abs(rl / v.rl - 1.0) < 1.0e-5 &&
     abs(rv / v.rv - 1.0) < 1.0e-5 && rl > 1.001 * rv) || return nothing

    liquid = _basic(T, rl, x, model, ql)
    vapor = _basic(T, rv, v.y, model, v.qv)
    residual = [
        log(rl / rv) + log(x[i]) - log(v.y[i]) +
        liquid.mu[i] - vapor.mu[i] for i in 1:2
    ]
    maximum(abs.(residual)) <= 2.0e-7 || return nothing
    return (
        P_Pa=P, y_vapor=v.y,
        rho_liquid_mol_m3=rl / NUMBER_DENSITY_FACTOR,
        rho_vapor_mol_m3=rv / NUMBER_DENSITY_FACTOR,
        converged=true,
        fugacity_residual=maximum(abs.(residual)),
        message="Converged to distinct mechanically stable liquid and vapor roots.",
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence at specified liquid
composition. The equations enforce pressure and both chemical-potential
equalities. Pure-composition endpoints use a pure saturation calculation.
Failures and unresolved critical endpoints return converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(T, model, i)
        sat === nothing && return _bubble_failure(
            "No distinct pure-fluid saturation roots were resolved at this temperature.")
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rho_l / NUMBER_DENSITY_FACTOR,
            rho_vapor_mol_m3=sat.rho_v / NUMBER_DENSITY_FACTOR,
            converged=true, fugacity_residual=abs(sat.delta),
            message="Converged pure-composition endpoint.",
        )
    end

    # Saturation pressures are initialization data only; no Raoult-law
    # approximation is used in the final coexistence equations.
    estimates = zeros(2)
    for i in 1:2
        sat = _pure_saturation(T, model, i)
        if sat !== nothing
            estimates[i] = sat.P
        else
            qp = _prepare(T, [1.0], _pure_model(model, i))
            tc_seed = model.epsilon[i] * (0.8 + 0.5 * model.m[i])
            estimates[i] = 0.05 * _scale(qp, T) *
                           exp(clamp(5.0 * (1.0 - tc_seed / T), -80.0, 80.0))
        end
    end
    all(v -> isfinite(v) && v > 0.0, estimates) ||
        return _bubble_failure("Could not construct finite coexistence starting values.")

    pseed = sum(x .* estimates)
    wseed = log(x[1]) - log(x[2]) + log(estimates[1]) - log(estimates[2])
    wx = log(x[1]) - log(x[2])
    ql = _prepare(T, x, model)
    bounds_l = _stationary(ql)
    lr = _density_roots(ql, T, pseed, bounds_l)
    eta_seed = !isempty(lr) && last(lr) > 0.08 ? last(lr) : 0.45
    eta_guesses = unique([eta_seed, 0.50, 0.28, 0.60])
    w_guesses = unique(clamp.([wseed, wx, 0.0, -3.0, 3.0, wseed - 2.0,
                              wseed + 2.0], -650.0, 650.0))
    residual = u -> begin
        v = _bubble_values(T, x, model, ql, u)
        v === nothing ? nothing : v.f
    end

    for pressure_factor in (1.0, 0.15, 3.0)
        for w in w_guesses, eta_l in eta_guesses
            y = _binary_composition(w)
            qv = _prepare(T, y, model)
            rl = eta_l / ql.c[4]
            rv = min(
                pressure_factor * pseed / (KB * T * 1.0e30),
                0.15 / qv.c[4],
                0.4 * rl,
            )
            rv = max(rv, 1.0e-250)
            initial = [log(rl), log(rv), w]
            solution = _newton_coexistence(residual, initial)
            solution === nothing && continue
            result = _accept_bubble(T, x, model, ql, bounds_l, solution)
            result === nothing || return result
        end
    end
    return _bubble_failure(
        "No distinct stable vapor-liquid solution passed pressure, fugacity, and branch checks.")
end

end