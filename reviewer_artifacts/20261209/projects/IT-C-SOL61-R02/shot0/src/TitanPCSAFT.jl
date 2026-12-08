module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30

# Gross and Sadowski (2001), Table 1, in increasing polynomial order.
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

# An internal first-order differential scalar. The four derivative axes are
# temperature, log(number density), and the two unconstrained mole fractions.
# This is sufficient for exact caloric and composition derivatives without
# a dependency on an automatic-differentiation package.
struct _Jet <: Number
    v::Float64
    d::NTuple{4,Float64}
end

_Jet(v::Real) = _Jet(Float64(v), (0.0, 0.0, 0.0, 0.0))
_seed(v::Real, axis::Int, scale::Real=1.0) =
    _Jet(Float64(v), ntuple(i -> i == axis ? Float64(scale) : 0.0, 4))

Base.zero(::_Jet) = _Jet(0.0)
Base.one(::_Jet) = _Jet(1.0)
Base.:+(a::_Jet, b::_Jet) =
    _Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4))
Base.:+(a::_Jet, b::Real) = _Jet(a.v + b, a.d)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, ntuple(i -> -a.d[i], 4))
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = a + (-b)
Base.:*(a::_Jet, b::_Jet) =
    _Jet(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4))
Base.:*(a::_Jet, b::Real) =
    _Jet(a.v * b, ntuple(i -> a.d[i] * b, 4))
Base.:*(a::Real, b::_Jet) = b * a
Base.inv(a::_Jet) =
    _Jet(inv(a.v), ntuple(i -> -a.d[i] / (a.v * a.v), 4))
Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0)
    value = a.v ^ n
    factor = n * a.v ^ (n - 1)
    return _Jet(value, ntuple(i -> factor * a.d[i], 4))
end

function Base.exp(a::_Jet)
    value = exp(a.v)
    return _Jet(value, ntuple(i -> value * a.d[i], 4))
end

Base.log(a::_Jet) =
    _Jet(log(a.v), ntuple(i -> a.d[i] / a.v, 4))
Base.log1p(a::_Jet) =
    _Jet(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), 4))

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _positive_vector(values, n, label)
    values isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    length(values) == n ||
        throw(ArgumentError("$label must have $n entries"))
    return [_positive(values[i], "$label[$i]") for i in 1:n]
end

function _parameters(x, m, sigma, epsilon, kij)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    xx = Float64.(x)
    all(v -> isfinite(v) && v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(xx)
    isfinite(total) && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= total
    mm = _positive_vector(m, n, "m")
    ss = _positive_vector(sigma, n, "sigma_A")
    ee = _positive_vector(epsilon, n, "epsilon_K")
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an $n by $n matrix"))
    kk = Float64.(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = average
            kk[j, i] = average
        end
    end
    return xx, (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

# Dimensionless Helmholtz energy and analytic compressibility factor.
# rho is molecular number density in inverse cubic angstroms. Mole fractions
# are deliberately unconstrained inside this kernel for partial derivatives.
function _terms(T, rho, x, p)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = zero(T + rho)
    s1 = zero(T + rho)
    s2 = zero(T + rho)
    s3 = zero(T + rho)
    for i in 1:n
        xm = x[i] * p.m[i]
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end
    eta = (pi / 6.0) * rho * s3
    zeta2 = (pi / 6.0) * rho * s2
    q = 1.0 - eta

    # Rescaled BMCSL expression avoids divisions by vanishing density.
    r12 = s1 * s2 / (s0 * s3)
    r23 = s2^3 / (s0 * s3^2)
    ahs = 3.0 * r12 * eta / q +
          r23 * eta / q^2 +
          (r23 - 1.0) * log1p(-eta)
    Zhs = eta / q +
          3.0 * r12 * eta / q^2 +
          r23 * (3.0 * eta^2 - eta^3) / q^3
    ahc = s0 * ahs
    Zhc = s0 * Zhs
    for i in 1:n
        halfd = d[i] / 2.0
        gminus = eta / q +
                 halfd * 3.0 * zeta2 / q^2 +
                 halfd^2 * 2.0 * zeta2^2 / q^3
        rhodg = eta / q^2 +
                halfd * (3.0 * zeta2 / q^2 +
                         6.0 * zeta2 * eta / q^3) +
                halfd^2 * (4.0 * zeta2^2 / q^3 +
                           6.0 * zeta2^2 * eta / q^4)
        chain = x[i] * (p.m[i] - 1.0)
        ahc -= chain * log1p(gminus)
        Zhc -= chain * rhodg / (1.0 + gminus)
    end

    C1 = inv(1.0 +
             s0 * (8.0 * eta - 2.0 * eta^2) / q^4 +
             (1.0 - s0) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (q^2 * (2.0 - eta)^2))
    C2 = -C1^2 *
         (s0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
          (1.0 - s0) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (q^3 * (2.0 - eta)^3))

    f = (s0 - 1.0) / s0
    g = f * (s0 - 2.0) / s0
    I1 = zero(T + rho)
    I2 = zero(T + rho)
    J1 = zero(T + rho)
    J2 = zero(T + rho)
    for k in 7:-1:1
        ai = A0[k] + f * A1[k] + g * A2[k]
        bi = B0[k] + f * B1[k] + g * B2[k]
        I1 = I1 * eta + ai
        I2 = I2 * eta + bi
        # J = derivative of eta * I with respect to eta.
        J1 = J1 * eta + k * ai
        J2 = J2 * eta + k * bi
    end

    E1 = zero(T + rho)
    E2 = zero(T + rho)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        epsilonij = sqrt(p.epsilon[i] * p.epsilon[j]) *
                    (1.0 - p.kij[i, j])
        eT = epsilonij / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        E1 += weight * eT
        E2 += weight * eT^2
    end
    adisp = -2.0 * pi * rho * I1 * E1 -
            pi * rho * s0 * C1 * I2 * E2
    Zdisp = -2.0 * pi * rho * J1 * E1 -
            pi * rho * s0 * (C1 * J2 + C2 * eta * I2) * E2
    return (a=ahc + adisp, Z=1.0 + Zhc + Zdisp, eta=eta)
end

function _volume_factor(T, x, p)
    s3 = 0.0
    for i in eachindex(x)
        d = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        s3 += x[i] * p.m[i] * d^3
    end
    c = (pi / 6.0) * NUMBER_DENSITY_FACTOR * s3
    isfinite(c) && c > 0.0 ||
        error("segment volume is outside the representable numerical range")
    return c
end

function _properties(T, rho_mol, x, p)
    rho = rho_mol * NUMBER_DENSITY_FACTOR
    tj = _seed(T, 1)
    rj = _seed(rho, 2, rho)
    xj = [_seed(x[i], i + 2) for i in eachindex(x)]
    result = _terms(tj, rj, xj, p)
    a = result.a.v
    Z = result.Z.v
    isfinite(Z) && Z > 0.0 ||
        error("fugacity requires a finite positive compressibility factor")
    aT = result.a.d[1]
    dxmean = sum(x[i] * result.a.d[i + 2] for i in eachindex(x))
    lnphi = [a + Z - 1.0 + result.a.d[i + 2] - dxmean - log(Z)
             for i in eachindex(x)]
    A = R * T * a
    H = R * T * (Z - 1.0 - T * aT)
    # Entropy departure from the ideal gas at the SAME T and molar density.
    # A same-T,same-P entropy departure would add R*log(Z).
    S = -R * (a + T * aT)
    all(isfinite, (A, H, S)) && all(isfinite, lnphi) ||
        error("thermodynamic properties are outside the numerical range")
    return (rho_mol_m3=rho_mol,
            P_Pa=rho_mol * R * T * Z,
            Z=Z,
            Ares_J_mol=A,
            Hres_J_mol=H,
            Sres_J_mol_K=S,
            lnphi=lnphi,
            eta=result.eta.v,
            converged=true)
end

function _peta(T, eta, x, p, c)
    eta == 0.0 && return 0.0
    rhom = eta / c
    result = _terms(T, rhom * NUMBER_DENSITY_FACTOR, x, p)
    return rhom * R * T * result.Z
end

# dP/d(rho_mol), divided by R*T. Differentiate the explicit Z expression.
function _slope(T, eta, x, p, c)
    eta == 0.0 && return 1.0
    rho = (eta / c) * NUMBER_DENSITY_FACTOR
    result = _terms(T, _seed(rho, 2, rho), x, p)
    return result.Z.v + result.Z.d[2]
end

const _ETA_MAX = 1.0 - 1.0e-7
const _ETA_GRID = sort!(unique(vcat(
    [0.0],
    collect(10.0 .^ range(-14.0, log10(0.025), length=110)),
    collect(range(0.025, 0.92, length=480)),
    [0.94, 0.96, 0.98, 0.99, 0.995, 0.999, 0.9999, _ETA_MAX]
)))

function _sign_root(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    isfinite(flo) && isfinite(fhi) &&
        signbit(flo) != signbit(fhi) ||
        error("root is not bracketed")
    for iteration in 1:110
        mid = (lo + hi) / 2.0
        fm = f(mid)
        isfinite(fm) || error("nonfinite value while bracketing a root")
        if fm == 0.0 || hi - lo <= 2.0e-12 * max(abs(mid), 1.0e-30)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

function _minimum_location(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa = f(a)
    fb = f(b)
    for iteration in 1:65
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

# Split density space at all detected pressure extrema. Refining small local
# minima of the slope also resolves narrow subcritical loops near criticality.
function _branches(T, x, p)
    c = _volume_factor(T, x, p)
    f = eta -> _slope(T, eta, x, p, c)
    values = [f(eta) for eta in _ETA_GRID]
    all(isfinite, values) ||
        error("nonfinite pressure derivative in density search")
    extrema = Float64[]
    for i in 1:(length(_ETA_GRID) - 1)
        lo = _ETA_GRID[i]
        hi = _ETA_GRID[i + 1]
        if values[i] == 0.0
            lo > 0.0 && push!(extrema, lo)
        elseif signbit(values[i]) != signbit(values[i + 1])
            push!(extrema, _sign_root(f, lo, hi))
        end
    end
    for i in 2:(length(_ETA_GRID) - 1)
        if 0.0 < values[i] < 0.05 &&
           values[i] < values[i - 1] &&
           values[i] < values[i + 1]
            lo = _ETA_GRID[i - 1]
            hi = _ETA_GRID[i + 1]
            minimum = _minimum_location(f, lo, hi)
            if f(minimum) < 0.0
                values[i - 1] > 0.0 &&
                    push!(extrema, _sign_root(f, lo, minimum))
                values[i + 1] > 0.0 &&
                    push!(extrema, _sign_root(f, minimum, hi))
            end
        end
    end
    sort!(extrema)
    distinct = Float64[]
    for eta in extrema
        if isempty(distinct) ||
           abs(eta - last(distinct)) > 1.0e-10 * max(eta, 1.0e-12)
            push!(distinct, eta)
        end
    end
    return (c=c, bounds=vcat([0.0], distinct, [_ETA_MAX]))
end

function _density_roots(T, P, x, p, branches)
    c = branches.c
    bounds = branches.bounds
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo = bounds[i]
        hi = bounds[i + 1]
        # Only increasing pressure branches are mechanically stable.
        _slope(T, (lo + hi) / 2.0, x, p, c) > 0.0 || continue
        flo = _peta(T, lo, x, p, c) - P
        fhi = _peta(T, hi, x, p, c) - P
        isfinite(flo) && isfinite(fhi) || continue
        flo <= 0.0 && fhi >= 0.0 || continue
        eta = (lo + hi) / 2.0
        if flo == 0.0
            eta = lo
        elseif fhi == 0.0
            eta = hi
        else
            for iteration in 1:120
                eta = (lo + hi) / 2.0
                fmid = _peta(T, eta, x, p, c) - P
                isfinite(fmid) ||
                    error("nonfinite pressure during density solution")
                # The second term accounts for cancellation in dense liquids
                # when positive pressure is tiny compared with rho*R*T.
                tolerance = max(1.0e-11 * P,
                                64.0 * eps(Float64) * R * T * eta / c)
                if abs(fmid) <= tolerance ||
                   hi - lo <= 2.0e-12 * max(eta, 1.0e-30)
                    break
                end
                if fmid < 0.0
                    lo = eta
                else
                    hi = eta
                end
            end
        end
        if eta > 0.0 && _slope(T, eta, x, p, c) > 0.0
            if isempty(roots) ||
               abs(eta - last(roots)) > 1.0e-10 * max(eta, 1.0e-30)
                push!(roots, eta)
            end
        end
    end
    return roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at fixed molar density.
All inputs use SI except segment diameters in angstrom. `epsilon_K` is
epsilon/kB in kelvin. Negative calculated pressures are allowed in this
fixed-density interface; they do not define a positive-pressure state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rhom = _positive(rho_mol_m3, "rho_mol_m3")
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    eta = rhom * _volume_factor(T, xx, p)
    0.0 < eta < 1.0 ||
        throw(DomainError(eta, "packing fraction must lie strictly between zero and one"))
    result = _terms(T, rhom * NUMBER_DENSITY_FACTOR, xx, p)
    P = rhom * R * T * result.Z
    A = R * T * result.a
    return (P_Pa=P, Z=result.Z, Ares_J_mol=A,
            converged=all(isfinite, (P, result.Z, A)))
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the root with the smallest molar Gibbs energy at the
specified composition; this is not a mixture flash.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, length(xx), "molar_mass_g_mol")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    branches = _branches(T, xx, p)
    roots = _density_roots(T, P, xx, p, branches)
    isempty(roots) &&
        error("no mechanically stable density root was found in 0 < eta < 1")
    states = [_properties(T, eta / branches.c, xx, p) for eta in roots]
    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(states)
    else
        departures = [sum(xx[i] * state.lnphi[i] for i in eachindex(xx))
                      for state in states]
        argmin(departures)
    end
    state = states[index]
    tolerance = max(1.0e-8 * P,
                    256.0 * eps(Float64) * state.rho_mol_m3 * R * T)
    ok = abs(state.P_Pa - P) <= tolerance
    meanmass = sum(xx .* masses) * 1.0e-3
    return merge(state, (rho_mass_kg_m3=state.rho_mol_m3 * meanmass,
                         converged=ok))
end

function _pure_parameters(p, i)
    return (m=[p.m[i]], sigma=[p.sigma[i]], epsilon=[p.epsilon[i]],
            kij=zeros(1, 1))
end

function _saturation_pair(T, P, p, branches)
    roots = _density_roots(T, P, [1.0], p, branches)
    length(roots) >= 2 || return nothing
    L = _properties(T, last(roots) / branches.c, [1.0], p)
    V = _properties(T, first(roots) / branches.c, [1.0], p)
    L.rho_mol_m3 > V.rho_mol_m3 * (1.0 + 1.0e-5) || return nothing
    return (F=L.lnphi[1] - V.lnphi[1], L=L, V=V)
end

function _saturation(T, p)
    branches = _branches(T, [1.0], p)
    length(branches.bounds) >= 4 || return nothing
    upper = _peta(T, branches.bounds[2], [1.0], p, branches.c)
    lower_spinodal = _peta(T, branches.bounds[end - 1],
                          [1.0], p, branches.c)
    isfinite(upper) && isfinite(lower_spinodal) &&
        upper > max(0.0, lower_spinodal) || return nothing
    width = upper - max(0.0, lower_spinodal)
    high = upper - width * 1.0e-8
    low = lower_spinodal > 0.0 ?
          lower_spinodal + width * 1.0e-8 :
          max(upper * 1.0e-8, 1.0e-12)
    high > low > 0.0 || return nothing
    atlow = _saturation_pair(T, low, p, branches)
    athigh = _saturation_pair(T, high, p, branches)
    atlow === nothing && return nothing
    athigh === nothing && return nothing
    # Extend the lower bracket for unusually low saturation pressures.
    for iteration in 1:6
        atlow.F >= 0.0 && break
        lower_spinodal > 0.0 && break
        low *= 0.01
        atlow = _saturation_pair(T, low, p, branches)
        atlow === nothing && return nothing
    end
    atlow.F >= 0.0 && athigh.F <= 0.0 || return nothing
    lo = log(low)
    hi = log(high)
    for iteration in 1:100
        lp = (lo + hi) / 2.0
        P = exp(lp)
        pair = _saturation_pair(T, P, p, branches)
        pair === nothing && return nothing
        if abs(pair.F) < 2.0e-10
            return (P=P, T=T, L=pair.L, V=pair.V)
        end
        if pair.F > 0.0
            lo = lp
        else
            hi = lp
        end
        hi - lo < 2.0e-11 && break
    end
    P = exp((lo + hi) / 2.0)
    pair = _saturation_pair(T, P, p, branches)
    pair !== nothing && abs(pair.F) < 2.0e-8 ||
        return nothing
    return (P=P, T=T, L=pair.L, V=pair.V)
end

function _numerical_failure(e)
    return e isa DomainError || e isa ErrorException ||
           e isa OverflowError || e isa DivideError
end

function _safe_saturation(T, p)
    try
        return _saturation(T, p)
    catch e
        _numerical_failure(e) || rethrow()
        return nothing
    end
end

# Pure coexistence estimates are used only to initialize the binary solver.
# For a supercritical component, extrapolate an actual subcritical EOS
# coexistence point using its EOS latent heat, not an external correlation.
function _pressure_guess(T, p, i)
    pure = _pure_parameters(p, i)
    reference_T = T
    for iteration in 1:12
        sat = _safe_saturation(reference_T, pure)
        if sat !== nothing
            latent = sat.V.Hres_J_mol - sat.L.Hres_J_mol
            exponent = latent / R * (1.0 / reference_T - 1.0 / T)
            guess = sat.P * exp(clamp(exponent, -40.0, 40.0))
            isfinite(guess) && guess > 0.0 && return guess
        end
        reference_T *= 0.8
    end
    return 0.02 * R * T / _volume_factor(T, [1.0], pure)
end

function _logistic(u)
    if u >= 0.0
        e = exp(-u)
        return 1.0 / (1.0 + e), e / (1.0 + e)
    else
        e = exp(u)
        return e / (1.0 + e), 1.0 / (1.0 + e)
    end
end

function _bubble_eval(T, q, x, p, liquid_branches)
    P = exp(q[1])
    isfinite(P) && P > 0.0 || return nothing
    y1, y2 = _logistic(q[2])
    y1 > 0.0 && y2 > 0.0 || return nothing
    y = [y1, y2]
    lr = _density_roots(T, P, x, p, liquid_branches)
    isempty(lr) && return nothing
    etaL = last(lr)
    if length(liquid_branches.bounds) >= 4
        etaL > liquid_branches.bounds[end - 1] || return nothing
    end
    vapor_branches = _branches(T, y, p)
    vr = _density_roots(T, P, y, p, vapor_branches)
    isempty(vr) && return nothing
    etaV = first(vr)
    if length(vapor_branches.bounds) >= 4
        etaV < vapor_branches.bounds[2] || return nothing
    end
    rhoL = etaL / liquid_branches.c
    rhoV = etaV / vapor_branches.c
    # Reject the identical-phase solution of the fugacity equations.
    rhoL > rhoV * (1.0 + 1.0e-5) || return nothing
    L = _properties(T, rhoL, x, p)
    V = _properties(T, rhoV, y, p)
    F = (log(x[1]) + L.lnphi[1] - log(y[1]) - V.lnphi[1],
         log(x[2]) + L.lnphi[2] - log(y[2]) - V.lnphi[2])
    all(isfinite, F) || return nothing
    return (F=F, L=L, V=V, y=y, P=P)
end

function _try_bubble_eval(T, q, x, p, branches)
    try
        return _bubble_eval(T, q, x, p, branches)
    catch e
        _numerical_failure(e) || rethrow()
        return nothing
    end
end

_fnorm(F) = max(abs(F[1]), abs(F[2]))

function _bubble_column(T, q, x, p, branches, base, axis)
    h = 2.0e-4
    for attempt in 1:6
        plus = (q[1] + (axis == 1 ? h : 0.0),
                q[2] + (axis == 2 ? h : 0.0))
        minus = (q[1] - (axis == 1 ? h : 0.0),
                 q[2] - (axis == 2 ? h : 0.0))
        fp = _try_bubble_eval(T, plus, x, p, branches)
        fm = _try_bubble_eval(T, minus, x, p, branches)
        if fp !== nothing && fm !== nothing
            return ((fp.F[1] - fm.F[1]) / (2.0 * h),
                    (fp.F[2] - fm.F[2]) / (2.0 * h))
        elseif fp !== nothing
            return ((fp.F[1] - base.F[1]) / h,
                    (fp.F[2] - base.F[2]) / h)
        elseif fm !== nothing
            return ((base.F[1] - fm.F[1]) / h,
                    (base.F[2] - fm.F[2]) / h)
        end
        h *= 0.25
    end
    return nothing
end

function _bubble_newton(T, initial, x, p, branches)
    q = initial
    base = _try_bubble_eval(T, q, x, p, branches)
    base === nothing && return nothing
    for iteration in 1:70
        normF = _fnorm(base.F)
        if normF < 2.0e-8
            return merge(base, (iterations=iteration, residual=normF))
        end
        c1 = _bubble_column(T, q, x, p, branches, base, 1)
        c2 = _bubble_column(T, q, x, p, branches, base, 2)
        directions = Tuple{Float64,Float64}[]
        if c1 !== nothing && c2 !== nothing
            det = c1[1] * c2[2] - c2[1] * c1[2]
            detscale = max(abs(c1[1] * c2[2]), abs(c2[1] * c1[2]), 1.0e-30)
            if isfinite(det) && abs(det) > 1.0e-12 * detscale
                dq1 = (-base.F[1] * c2[2] + c2[1] * base.F[2]) / det
                dq2 = (-c1[1] * base.F[2] + base.F[1] * c1[2]) / det
                all(isfinite, (dq1, dq2)) && push!(directions, (dq1, dq2))
            end
        end
        # A normalized fugacity substitution direction is a useful fallback
        # when the two-variable Jacobian is poorly conditioned.
        fmax = max(base.F[1], base.F[2])
        logQ = fmax + log(base.y[1] * exp(base.F[1] - fmax) +
                          base.y[2] * exp(base.F[2] - fmax))
        push!(directions, (logQ, base.F[1] - base.F[2]))
        accepted = false
        for direction in directions
            scale = max(1.0, abs(direction[1]) / 1.25,
                        abs(direction[2]) / 3.0)
            dq = (direction[1] / scale, direction[2] / scale)
            alpha = 1.0
            for attempt in 1:22
                trialq = (q[1] + alpha * dq[1], q[2] + alpha * dq[2])
                trial = _try_bubble_eval(T, trialq, x, p, branches)
                if trial !== nothing &&
                   _fnorm(trial.F) < normF * (1.0 - 1.0e-4 * alpha)
                    q = trialq
                    base = trial
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(reason)
    return (P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false,
            reason=reason)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary liquid-vapor coexistence by equality of component
fugacities. Pure endpoints use the corresponding pure saturation problem.
A failed or indistinguishable-phase calculation returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two component entries"))
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")
    if x[1] == 0.0 || x[2] == 0.0
        active = x[1] == 0.0 ? 2 : 1
        sat = _safe_saturation(T, _pure_parameters(p, active))
        sat === nothing &&
            return _bubble_failure("no resolved pure liquid-vapor coexistence at this temperature")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.L.rho_mol_m3,
                rho_vapor_mol_m3=sat.V.rho_mol_m3,
                converged=true, residual=abs(sat.L.lnphi[1] - sat.V.lnphi[1]))
    end
    branches = try
        _branches(T, x, p)
    catch e
        _numerical_failure(e) || rethrow()
        return _bubble_failure("liquid density branches could not be resolved")
    end
    guesses = try
        [_pressure_guess(T, p, i) for i in 1:2]
    catch e
        _numerical_failure(e) || rethrow()
        return _bubble_failure("initial coexistence estimates could not be computed")
    end
    P0 = x[1] * guesses[1] + x[2] * guesses[2]
    isfinite(P0) && P0 > 0.0 ||
        return _bubble_failure("initial pressure is outside the numerical range")
    u0 = log(x[1]) + log(guesses[1]) - log(x[2]) - log(guesses[2])
    seeds = Tuple{Float64,Float64}[]
    for factor in (1.0, 0.5, 0.25, 2.0, 0.1, 4.0, 0.02)
        push!(seeds, (log(P0) + log(factor), u0))
    end
    for u in (0.0, -2.0, 2.0, -5.0, 5.0)
        for factor in (0.5, 1.0, 0.1)
            push!(seeds, (log(P0) + log(factor), u))
        end
    end
    for initial in seeds
        result = _bubble_newton(T, initial, x, p, branches)
        if result !== nothing
            # Verify both phase pressures as well as fugacity equality.
            toleranceL = max(1.0e-7 * result.P,
                             256.0 * eps(Float64) * R * T * result.L.rho_mol_m3)
            toleranceV = max(1.0e-7 * result.P,
                             256.0 * eps(Float64) * R * T * result.V.rho_mol_m3)
            if abs(result.L.P_Pa - result.P) <= toleranceL &&
               abs(result.V.P_Pa - result.P) <= toleranceV
                return (P_Pa=result.P,
                        y_vapor=result.y ./ sum(result.y),
                        rho_liquid_mol_m3=result.L.rho_mol_m3,
                        rho_vapor_mol_m3=result.V.rho_mol_m3,
                        converged=true,
                        residual=result.residual,
                        iterations=result.iterations)
            end
        end
    end
    return _bubble_failure("no distinct, mechanically stable liquid-vapor solution converged")
end

end