module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R_GAS, AVOGADRO

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1e-30
const ETA_LIMIT = pi / (3 * sqrt(2.0))
const ETA_SEARCH_MAX = ETA_LIMIT * (1 - 1e-10)

# Full-precision coefficients from PERTPAR, in increasing polynomial order.
const AC = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)
const BC = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

# A private scalar jet carries value, first derivative, and second derivative.
# Derivatives are propagated through the same Helmholtz expression used for
# every property. No finite differences are used for thermodynamic properties.
struct _Jet
    v::Float64
    d::Float64
    dd::Float64
end

_Jet(v::Real) = _Jet(Float64(v), 0.0, 0.0)
_value(v::Real) = Float64(v)
_value(v::_Jet) = v.v

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::_Jet, b::Real) = _Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, -a.d, -a.dd)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = a + (-b)
Base.:*(a::_Jet, b::_Jet) = _Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2 * a.d * b.d + a.v * b.dd,
)
Base.:*(a::_Jet, b::Real) = _Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet)
    iv = inv(a.v)
    return _Jet(iv, -a.d * iv^2, 2 * a.d^2 * iv^3 - a.dd * iv^2)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = _Jet(a.v / b, a.d / b, a.dd / b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0)
    n == 1 && return a
    f = a.v^n
    fp = n * a.v^(n - 1)
    fpp = n * (n - 1) * a.v^(n - 2)
    return _Jet(f, fp * a.d, fp * a.dd + fpp * a.d^2)
end

function Base.exp(a::_Jet)
    ev = exp(a.v)
    return _Jet(ev, ev * a.d, ev * (a.dd + a.d^2))
end

function Base.log(a::_Jet)
    return _Jet(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
end

function Base.log1p(a::_Jet)
    q = 1 + a.v
    return _Jet(log1p(a.v), a.d / q, a.dd / q - (a.d / q)^2)
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(v))
    all(isfinite, result) || throw(ArgumentError("$name must contain finite values"))
    return result
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = Float64(T)
    (isfinite(temperature) && temperature > 0) ||
        throw(ArgumentError("temperature must be finite and positive, in K"))
    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(xv)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    (length(mv) == n && length(sv) == n && length(ev) == n) ||
        throw(ArgumentError("component parameter and composition lengths must agree"))
    all(v -> v >= 0, xv) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    (sx > 0 && abs(sx - 1) <= 1e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx
    all(v -> v > 0, mv) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, sv) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0, ev) ||
        throw(ArgumentError("segment energy parameters must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <=
                1e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            average = (kv[i, j] + kv[j, i]) / 2
            kv[i, j] = average
            kv[j, i] = average
        end
    end
    return temperature, xv, _Model(mv, sv, ev, kv)
end

function _masses(masses, n)
    result = _vector(masses, "molar_mass_g_mol")
    length(result) == n || throw(ArgumentError("molar mass length must agree with x"))
    all(v -> v > 0, result) || throw(ArgumentError("molar masses must be positive"))
    return result
end

function _positive_pressure(P)
    pressure = Float64(P)
    (isfinite(pressure) && pressure > 0) ||
        throw(ArgumentError("pressure must be finite and positive, in Pa"))
    return pressure
end

# This function deliberately does not normalize x. Independent composition
# derivatives must hold every other x_j and total molecular density fixed.
function _kernel(T, x, model::_Model)
    n = length(x)
    d = [
        model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
        for i in 1:n
    ]
    mbar = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        xm = x[i] * model.m[i]
        mbar += xm
        c1 += xm * d[i]
        c2 += xm * d[i]^2
        c3 += xm * d[i]^3
    end
    c0 = (pi / 6) * mbar
    c1 *= pi / 6
    c2 *= pi / 6
    c3 *= pi / 6
    f1 = 1 - 1 / mbar
    f2 = f1 * (1 - 2 / mbar)
    a = [AC[i][1] + f1 * AC[i][2] + f2 * AC[i][3] for i in 1:7]
    b = [BC[i][1] + f1 * BC[i][2] + f2 * BC[i][3] for i in 1:7]
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2
        eij = (1 - model.kij[i, j]) *
              sqrt(model.epsilon[i]) * sqrt(model.epsilon[j])
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        order1 += weight * (eij / T)
        order2 += weight * (eij / T)^2
    end
    return (
        x=x, m=model.m, d=d, mbar=mbar,
        c0=c0, c1=c1, c2=c2, c3=c3,
        a=a, b=b, order1=order1, order2=order2,
    )
end

function _check_kernel(k)
    values = (k.c0, k.c1, k.c2, k.c3, k.mbar, k.order1, k.order2)
    all(v -> isfinite(_value(v)), values) &&
        _value(k.c3) > 0 ||
        throw(DomainError(values, "parameters produce an unrepresentable EOS kernel"))
    return k
end

function _poly(coefficients, eta)
    result = coefficients[7]
    for i in 6:-1:1
        result = result * eta + coefficients[i]
    end
    return result
end

# rho is molecular number density in angstrom^-3. The hard-sphere formula
# is rearranged using density-independent moments, removing all 0/0 terms
# at zero density. log1p also preserves the dilute limit.
function _a_rho(rho, k)
    eta = rho * k.c3
    q = 1 - eta
    hs = 3 * rho * k.c1 * k.c2 / (k.c0 * q) +
         rho * k.c2^3 / (k.c0 * k.c3 * q^2) +
         (k.c2^3 / (k.c0 * k.c3^2) - 1) * log1p(-eta)
    hc = k.mbar * hs
    for i in eachindex(k.x)
        contact = (k.d[i] / 2) * rho * k.c2
        gminus1 = eta / q + 3 * contact / q^2 + 2 * contact^2 / q^3
        hc -= k.x[i] * (k.m[i] - 1) * log1p(gminus1)
    end
    # Corrected Eq. A.11: C1 is the reciprocal of this expression.
    c1 = inv(
        1 + k.mbar * (8 * eta - 2 * eta^2) / q^4 +
        (1 - k.mbar) *
        (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (q * (2 - eta))^2
    )
    dispersion = -2 * pi * rho * _poly(k.a, eta) * k.order1 -
                 pi * rho * k.mbar * c1 * _poly(k.b, eta) * k.order2
    return hc + dispersion
end

_helmholtz(T, rho, x, model) = _a_rho(rho, _kernel(T, x, model))

function _pressure_eta(T, eta, k)
    ej = _Jet(Float64(eta), 1.0, 0.0)
    a = _a_rho(ej / k.c3, k)
    z = 1 + eta * a.d
    scale = R_GAS * T / (NUMBER_DENSITY_FACTOR * k.c3)
    pressure = scale * eta * z
    slope = scale * (1 + 2 * eta * a.d + eta^2 * a.dd)
    return (P_Pa=pressure, Z=z, a=a.v, dp_deta=slope)
end

function _slope_zero(T, k, lo, hi)
    flo = _pressure_eta(T, lo, k).dp_deta
    for iteration in 1:80
        mid = (lo + hi) / 2
        fm = _pressure_eta(T, mid, k).dp_deta
        if fm == 0 || hi - lo <= 2e-14
            return mid
        end
        if (flo < 0) == (fm < 0)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# Locate extrema before pressure roots, so a narrow pressure-root pair is
# not lost merely because both roots lie between pressure scan points.
function _spinodals(T, k)
    grid = sort!(unique(vcat(
        [0.0],
        collect(10.0 .^ range(-14, -2; length=73)),
        collect(range(0.0, ETA_SEARCH_MAX; length=481)),
    )))
    result = Float64[]
    previous_eta = grid[1]
    previous_slope = _pressure_eta(T, previous_eta, k).dp_deta
    for eta in grid[2:end]
        slope = _pressure_eta(T, eta, k).dp_deta
        if isfinite(slope) && isfinite(previous_slope)
            if slope == 0
                push!(result, eta)
            elseif previous_slope != 0 && (slope < 0) != (previous_slope < 0)
                root = _slope_zero(T, k, previous_eta, eta)
                if isempty(result) || abs(root - result[end]) > 1e-12
                    push!(result, root)
                end
            end
        end
        previous_eta = eta
        previous_slope = slope
    end
    return sort!(unique(result))
end

function _pressure_root(T, P, k, lo, hi)
    left = lo
    right = hi
    scale = R_GAS * T / (NUMBER_DENSITY_FACTOR * k.c3)
    eta = P / scale
    if !(left < eta < right)
        eta = (left + right) / 2
    end
    tolerance = max(1e-5, 1e-10 * P)
    for iteration in 1:120
        state = _pressure_eta(T, eta, k)
        residual = state.P_Pa - P
        abs(residual) <= tolerance && return eta
        if residual < 0
            left = eta
        else
            right = eta
        end
        candidate = eta - residual / state.dp_deta
        if !isfinite(candidate) || !(left < candidate < right) ||
           abs(candidate - eta) > 0.8 * (right - left)
            candidate = (left + right) / 2
        end
        if candidate == eta || right - left <= 8 * eps(max(abs(eta), 1e-12))
            final = _pressure_eta(T, candidate, k)
            return abs(final.P_Pa - P) <= tolerance ? candidate : nothing
        end
        eta = candidate
    end
    return nothing
end

function _density_roots(T, P, k, extrema=_spinodals(T, k))
    bounds = vcat([0.0], extrema, [ETA_SEARCH_MAX])
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        hi > lo || continue
        _pressure_eta(T, (lo + hi) / 2, k).dp_deta > 0 || continue
        pl = _pressure_eta(T, lo, k).P_Pa
        ph = _pressure_eta(T, hi, k).P_Pa
        (isfinite(pl) && isfinite(ph) && pl <= P <= ph) || continue
        eta = _pressure_root(T, P, k, lo, hi)
        eta === nothing && continue
        state = _pressure_eta(T, eta, k)
        if eta > 0 && state.Z > 0 && state.dp_deta > 0 &&
           (isempty(roots) || abs(eta - roots[end]) > 1e-11)
            push!(roots, eta)
        end
    end
    return roots
end

function _select_root(T, P, k, phase)
    roots = _density_roots(T, P, k)
    isempty(roots) && throw(DomainError(
        P, "no mechanically stable density root found below the close-packing limit"
    ))
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    energies = [
        begin
            state = _pressure_eta(T, eta, k)
            state.a + state.Z - 1 - log(state.Z)
        end
        for eta in roots
    ]
    return roots[argmin(energies)]
end

function _chemical(T, eta, x, model, k)
    state = _pressure_eta(T, eta, k)
    rho = eta / k.c3
    gradient = zeros(length(x))
    for j in eachindex(x)
        xj = [_Jet(x[i], i == j ? 1.0 : 0.0, 0.0) for i in eachindex(x)]
        gradient[j] = _helmholtz(T, rho, xj, model).d
    end
    average = sum(x .* gradient)
    lnphi = [
        state.a + state.Z - 1 - log(state.Z) + gradient[j] - average
        for j in eachindex(x)
    ]
    all(isfinite, lnphi) ||
        throw(DomainError(lnphi, "nonfinite residual chemical potential"))
    return lnphi
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at a prescribed molar density.
Zero density is accepted as the ideal-gas limit. Negative densities and
packing fractions at or above close packing are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    density = Float64(rho_mol_m3)
    (isfinite(density) && density >= 0) ||
        throw(ArgumentError("molar density must be finite and nonnegative, in mol/m3"))
    k = _check_kernel(_kernel(T, xv, model))
    eta = density * NUMBER_DENSITY_FACTOR * k.c3
    eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction reaches or exceeds close packing"))
    state = _pressure_eta(T, eta, k)
    all(isfinite, (state.P_Pa, state.Z, state.a, state.dp_deta)) ||
        throw(DomainError(density, "nonfinite fixed-density EOS result"))
    return (
        P_Pa=state.P_Pa, Z=state.Z, Ares_J_mol=R_GAS * T * state.a,
        eta=eta,
        dP_drho_Pa_m3_mol=state.dp_deta * NUMBER_DENSITY_FACTOR * k.c3,
        mechanically_stable=state.dp_deta > 0,
        converged=true,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous density root.
`phase` is "vapor", "liquid", or "stable". The stable choice minimizes
molar Gibbs energy among density roots at the specified composition.

Sres_J_mol_K uses the fixed-density entropy reference of the public table.
Sres_PT_J_mol_K additionally provides the fixed-pressure reference.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T, xv, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_pressure(P_Pa)
    masses = _masses(molar_mass_g_mol, length(xv))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    k = _check_kernel(_kernel(T, xv, model))
    eta = _select_root(T, P, k, branch)
    state = _pressure_eta(T, eta, k)
    rho_number = eta / k.c3
    rho_molar = rho_number / NUMBER_DENSITY_FACTOR
    aT = _helmholtz(_Jet(T, 1.0, 0.0), rho_number, xv, model).d
    ares = R_GAS * T * state.a
    hres = R_GAS * T * (-T * aT + state.Z - 1)
    # The public values use Sres(T,rho), before the Eq. A.47 correction.
    sres = R_GAS * (-T * aT - state.a)
    sres_pt = sres + R_GAS * log(state.Z)
    gres_pt = R_GAS * T * (state.a + state.Z - 1 - log(state.Z))
    lnphi = _chemical(T, eta, xv, model, k)
    all(isfinite, (rho_molar, state.Z, ares, hres, sres, sres_pt, gres_pt)) ||
        throw(DomainError((T, P), "nonfinite homogeneous-state properties"))
    return (
        rho_mol_m3=rho_molar,
        rho_mass_kg_m3=rho_molar * sum(xv .* masses) / 1000,
        P_Pa=state.P_Pa, Z=state.Z,
        Ares_J_mol=ares, Hres_J_mol=hres, Sres_J_mol_K=sres,
        Sres_PT_J_mol_K=sres_pt, Gres_PT_J_mol=gres_pt,
        phi=exp.(lnphi), lnphi=lnphi, eta=eta,
        pressure_residual=(state.P_Pa - P) / P,
        converged=true,
    )
end

function _bubble_failure(x, message)
    return (
        P_Pa=NaN, y_vapor=copy(x),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
    )
end

function _pure_coexistence(T, P, k, extrema)
    roots = _density_roots(T, P, k, extrema)
    length(roots) >= 2 || return nothing
    vapor = _pressure_eta(T, first(roots), k)
    liquid = _pressure_eta(T, last(roots), k)
    gv = vapor.a + vapor.Z - 1 - log(vapor.Z)
    gl = liquid.a + liquid.Z - 1 - log(liquid.Z)
    return (r=gl - gv, etaL=last(roots), etaV=first(roots))
end

function _pure_saturation(T, model)
    k = _check_kernel(_kernel(T, [1.0], model))
    extrema = _spinodals(T, k)
    length(extrema) >= 2 || return nothing
    for i in 1:(length(extrema) - 1)
        e1, e2 = extrema[i], extrema[i + 1]
        _pressure_eta(T, (e1 + e2) / 2, k).dp_deta < 0 || continue
        pmax = _pressure_eta(T, e1, k).P_Pa
        pmin = _pressure_eta(T, e2, k).P_Pa
        pmax > max(pmin, 0.0) || continue
        span = pmax - pmin
        low = max(pmin + span * 1e-7, pmax * 1e-9, 1e-6)
        high = pmax - span * 1e-7
        low < high || continue
        elo = _pure_coexistence(T, low, k, extrema)
        ehi = _pure_coexistence(T, high, k, extrema)
        (elo === nothing || ehi === nothing) && continue
        elo.r * ehi.r <= 0 || continue
        qlo, qhi = log(low), log(high)
        rlo = elo.r
        for iteration in 1:100
            q = (qlo + qhi) / 2
            P = exp(q)
            result = _pure_coexistence(T, P, k, extrema)
            result === nothing && break
            if abs(result.r) <= 5e-10
                rhoL = result.etaL / (k.c3 * NUMBER_DENSITY_FACTOR)
                rhoV = result.etaV / (k.c3 * NUMBER_DENSITY_FACTOR)
                rhoL > rhoV * (1 + 1e-4) || return nothing
                return (P=P, rhoL=rhoL, rhoV=rhoV, residual=abs(result.r))
            end
            if (result.r < 0) == (rlo < 0)
                qlo = q
                rlo = result.r
            else
                qhi = q
            end
        end
    end
    return nothing
end

function _logistic(w)
    if w >= 0
        return inv(1 + exp(-w))
    else
        ew = exp(w)
        return ew / (1 + ew)
    end
end

_logsumexp(v) = maximum(v) + log(sum(exp.(v .- maximum(v))))
_merit(e) = e.r[1]^2 + e.r[2]^2
_residual(e) = max(abs(e.r[1]), abs(e.r[2]))

# At a trial pressure, use the dense branch for the given liquid composition
# and the dilute branch for the trial vapor composition. Spinodal restrictions
# prevent a vanished vapor branch from being replaced by a liquid root.
function _bubble_eval(T, x, model, kL, extremaL, q, w)
    (isfinite(q) && isfinite(w) && -600 < q < 600 && abs(w) <= 28) ||
        return nothing
    P = exp(q)
    y1 = _logistic(w)
    y = [y1, 1 - y1]
    minimum(y) > 0 || return nothing
    rootsL = _density_roots(T, P, kL, extremaL)
    isempty(rootsL) && return nothing
    etaL = last(rootsL)
    if length(extremaL) >= 2 && etaL <= last(extremaL)
        return nothing
    end
    kV = _kernel(T, y, model)
    extremaV = _spinodals(T, kV)
    rootsV = _density_roots(T, P, kV, extremaV)
    isempty(rootsV) && return nothing
    etaV = first(rootsV)
    if !isempty(extremaV) && etaV >= first(extremaV)
        return nothing
    end
    rhoL = etaL / (kL.c3 * NUMBER_DENSITY_FACTOR)
    rhoV = etaV / (kV.c3 * NUMBER_DENSITY_FACTOR)
    rhoL > rhoV * (1 + 1e-4) || return nothing
    lnL = _chemical(T, etaL, x, model, kL)
    lnV = _chemical(T, etaV, y, model, kV)
    r = (
        log(x[1]) + lnL[1] - log(y[1]) - lnV[1],
        log(x[2]) + lnL[2] - log(y[2]) - lnV[2],
    )
    all(isfinite, r) || return nothing
    return (r=r, P=P, y=y, rhoL=rhoL, rhoV=rhoV)
end

function _bubble_column(T, x, model, kL, extremaL, q, w, base, which)
    h = 1e-4
    plus = which == 1 ?
        _bubble_eval(T, x, model, kL, extremaL, q + h, w) :
        _bubble_eval(T, x, model, kL, extremaL, q, w + h)
    minus = which == 1 ?
        _bubble_eval(T, x, model, kL, extremaL, q - h, w) :
        _bubble_eval(T, x, model, kL, extremaL, q, w - h)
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
    return nothing
end

function _bubble_line_search(T, x, model, kL, extremaL, q, w, base, dq, dw)
    (isfinite(dq) && isfinite(dw)) || return nothing
    divisor = max(1.0, abs(dq) / 1.25, abs(dw) / 2.5)
    dq /= divisor
    dw /= divisor
    alpha = 1.0
    for iteration in 1:13
        qnew, wnew = q + alpha * dq, w + alpha * dw
        candidate = _bubble_eval(T, x, model, kL, extremaL, qnew, wnew)
        if candidate !== nothing &&
           (_merit(candidate) < _merit(base) * (1 - 1e-4 * alpha) ||
            _residual(candidate) <= 5e-9)
            return (q=qnew, w=wnew, value=candidate)
        end
        alpha /= 2
    end
    return nothing
end

function _bubble_newton(T, x, model, kL, extremaL, q, w)
    base = _bubble_eval(T, x, model, kL, extremaL, q, w)
    base === nothing && return nothing
    for iteration in 1:65
        _residual(base) <= 5e-9 &&
            return (value=base, iterations=iteration)
        colq = _bubble_column(T, x, model, kL, extremaL, q, w, base, 1)
        colw = _bubble_column(T, x, model, kL, extremaL, q, w, base, 2)
        (colq === nothing || colw === nothing) && return nothing
        a, c = colq
        b, d = colw
        r1, r2 = base.r
        determinant = a * d - b * c
        next = nothing
        if isfinite(determinant) && abs(determinant) > 1e-12
            dq = (-d * r1 + b * r2) / determinant
            dw = (c * r1 - a * r2) / determinant
            next = _bubble_line_search(
                T, x, model, kL, extremaL, q, w, base, dq, dw
            )
        end
        # Regularized least-squares steps provide a descent direction when
        # the Newton Jacobian is nearly singular or a branch boundary intervenes.
        if next === nothing
            aa = a^2 + c^2
            ab = a * b + c * d
            bb = b^2 + d^2
            gq = a * r1 + c * r2
            gw = b * r1 + d * r2
            for damping in (1e-6, 1e-4, 1e-2, 0.1, 1.0, 10.0)
                u = aa + damping * max(aa, 1.0)
                v = bb + damping * max(bb, 1.0)
                det = u * v - ab^2
                det > 0 || continue
                dq = (-v * gq + ab * gw) / det
                dw = (ab * gq - u * gw) / det
                next = _bubble_line_search(
                    T, x, model, kL, extremaL, q, w, base, dq, dw
                )
                next !== nothing && break
            end
        end
        next === nothing && return nothing
        q, w, base = next.q, next.w, next.value
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point using explicit parameters.
The two component fugacities and both phase pressures are matched.
Pure-component endpoints are handled by a saturation calculation.
Unavailable or unresolved two-phase equilibria return converged=false.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    if length(x) == 1 || minimum(x) == 0
        active = argmax(x)
        pure = _Model(
            [model.m[active]], [model.sigma[active]],
            [model.epsilon[active]], zeros(1, 1),
        )
        result = _pure_saturation(T, pure)
        result === nothing && return _bubble_failure(
            x, "no distinct pure-fluid saturation phases resolved at this temperature"
        )
        return (
            P_Pa=result.P, y_vapor=copy(x),
            rho_liquid_mol_m3=result.rhoL,
            rho_vapor_mol_m3=result.rhoV,
            equilibrium_residual=result.residual, converged=true,
        )
    end

    kL = _check_kernel(_kernel(T, x, model))
    extremaL = _spinodals(T, kL)
    scale = R_GAS * T / (NUMBER_DENSITY_FACTOR * kL.c3)
    pressure_floor = length(extremaL) >= 2 ?
        max(0.0, _pressure_eta(T, last(extremaL), kL).P_Pa) : 0.0
    margin = max(scale * 1e-7, 1e-6)
    reference_pressure = 1.01 * pressure_floor + margin
    pressures = Float64[]
    roots = _density_roots(T, reference_pressure, kL, extremaL)
    if !isempty(roots)
        lp = _chemical(T, last(roots), x, model, kL)
        estimate_log = log(reference_pressure) + _logsumexp(log.(x) .+ lp)
        if isfinite(estimate_log) && -600 < estimate_log < 600
            push!(pressures, max(exp(estimate_log), pressure_floor + margin))
        end
    end
    append!(pressures, [
        reference_pressure,
        1.5 * reference_pressure,
        3 * reference_pressure,
        0.001 * scale, 0.003 * scale, 0.01 * scale,
        0.03 * scale, 0.08 * scale, 0.15 * scale,
    ])
    pressures = unique([
        max(P, pressure_floor + margin) for P in pressures
        if isfinite(P) && P > 0
    ])
    wx = log(x[1] / x[2])
    for P in pressures
        rootsL = _density_roots(T, P, kL, extremaL)
        isempty(rootsL) && continue
        etaL = last(rootsL)
        if length(extremaL) >= 2 && etaL <= last(extremaL)
            continue
        end
        lp = _chemical(T, etaL, x, model, kL)
        wideal = wx + lp[1] - lp[2]
        guesses = unique([
            clamp(wideal, -24.0, 24.0),
            clamp(wx + 2, -24.0, 24.0),
            clamp(wx - 2, -24.0, 24.0),
            4.0, -4.0,
        ])
        for w in guesses
            result = _bubble_newton(T, x, model, kL, extremaL, log(P), w)
            result === nothing && continue
            final = result.value
            return (
                P_Pa=final.P,
                y_vapor=final.y ./ sum(final.y),
                rho_liquid_mol_m3=final.rhoL,
                rho_vapor_mol_m3=final.rhoV,
                equilibrium_residual=_residual(final),
                iterations=result.iterations,
                converged=true,
            )
        end
    end
    return _bubble_failure(
        x, "no distinct vapor-liquid bubble solution converged from the parameter-based starts"
    )
end

end