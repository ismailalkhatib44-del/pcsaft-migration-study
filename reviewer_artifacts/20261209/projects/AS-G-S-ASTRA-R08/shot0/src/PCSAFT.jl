module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)
const COMPLEX_STEP = 1.0e-25

# Gross's supplied full-precision coefficients. The second set in the
# Fortran source is multiplied by the polynomial index plus one.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const BP_RAW = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690, 0.34975477607218, -0.12787874908050),
    (-1.33419498282114, 1.29752244631769, -3.05195205099107),
    (-5.25089420371162, -4.30386791194303, 5.16051899359931),
    (5.37112827253230, 38.5344528930499, -7.76088601041257),
    (34.4252230677698, -26.9710769414608, 15.6044623461691),
    (-50.8003365888685, -23.6010990650801, -4.23812936930675)
)
const BP = ntuple(i -> ntuple(j -> i * BP_RAW[i][j], 3), 7)

# A scalar value and its first two derivatives. This small internal type
# differentiates the Helmholtz expression with respect to packing fraction.
struct Jet
    value::Float64
    first::Float64
    second::Float64
end

Base.zero(::Jet) = Jet(0.0, 0.0, 0.0)
Base.:+(a::Jet, b::Jet) =
    Jet(a.value + b.value, a.first + b.first, a.second + b.second)
Base.:+(a::Jet, b::Real) = Jet(a.value + b, a.first, a.second)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.value, -a.first, -a.second)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

Base.:*(a::Jet, b::Jet) = Jet(
    a.value * b.value,
    a.first * b.value + a.value * b.first,
    a.second * b.value + 2.0 * a.first * b.first + a.value * b.second
)
Base.:*(a::Jet, b::Real) =
    Jet(a.value * b, a.first * b, a.second * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    q = inv(a.value)
    return Jet(q, -a.first * q^2,
               2.0 * a.first^2 * q^3 - a.second * q^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0, 0.0, 0.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return Jet(a.value^n,
               n * a.value^(n - 1) * a.first,
               n * (n - 1) * a.value^(n - 2) * a.first^2 +
               n * a.value^(n - 1) * a.second)
end

function Base.log1p(a::Jet)
    q = inv(1.0 + a.value)
    return Jet(log1p(a.value), a.first * q,
               a.second * q - a.first^2 * q^2)
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _validate(T, x, m, sigma, epsilon, kij; mass=nothing)
    temperature = _positive(T, "temperature")
    for (a, name) in ((x, "composition"), (m, "m"), (sigma, "sigma_A"),
                      (epsilon, "epsilon_K"))
        a isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    end
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(length(a) == n for a in (m, sigma, epsilon)) ||
        throw(DimensionMismatch("component vectors must have equal lengths"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))

    xx = Float64.(x)
    mm = Float64.(m)
    ss = Float64.(sigma)
    ee = Float64.(epsilon)
    kk = Float64.(kij)
    all(isfinite, xx) && all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(xx)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= total

    for (a, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(z -> isfinite(z) && z > 0.0, a) ||
            throw(ArgumentError("$name entries must be finite and positive"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = average
            kk[j, i] = average
        end
    end

    masses = Float64[]
    if mass !== nothing
        mass isa AbstractVector ||
            throw(ArgumentError("molar masses must be a vector"))
        length(mass) == n ||
            throw(DimensionMismatch("molar masses must match the components"))
        masses = Float64.(mass)
        all(z -> isfinite(z) && z > 0.0, masses) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end
    return (T=temperature, x=xx, m=mm, sigma=ss, epsilon=ee,
            kij=kk, mass=masses)
end

# This preparation also accepts complex T or unconstrained complex x.
# No normalization is performed here: composition derivatives must keep
# the other mole fractions independent, as in Appendix A.33.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    mb = sum(x[i] * m[i] for i in 1:n)
    q = [pi / 6.0 * sum(x[i] * m[i] * d[i]^j for i in 1:n)
         for j in 0:3]
    h1 = (mb - 1.0) / mb
    h2 = h1 * (mb - 2.0) / mb
    a = [AP[j][1] + h1 * AP[j][2] + h2 * AP[j][3] for j in 1:7]
    b = [BP[j][1] + h1 * BP[j][2] + h2 * BP[j][3] for j in 1:7]
    order1 = zero(T + x[1])
    order2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        uij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        order1 += weight * uij
        order2 += weight * uij^2
    end
    return (x=x, m=m, mb=mb, d=d, q0=q[1], q1=q[2], q2=q[3],
            q3=q[4], a=a, b=b, order1=order1, order2=order2,
            scale=R * T / (NUMBER_DENSITY_FACTOR * q[4]))
end

_prepare(v) = _prepare(v.T, v.x, v.m, v.sigma, v.epsilon, v.kij)

function _poly(coefficients, eta)
    value = coefficients[7]
    for j in 6:-1:1
        value = value * eta + coefficients[j]
    end
    return value
end

# Reduced residual molar Helmholtz energy a = Ares/(R*T).
# The rearranged hard-sphere formula eliminates all divisions by density.
# It is analytic at eta=0 and preserves the dilute limit.
function _helmholtz(eta, c)
    u = 1.0 - eta
    ratio_a = c.q1 * c.q2 / (c.q0 * c.q3)
    ratio_b = c.q2^3 / (c.q0 * c.q3^2)
    ahs = 3.0 * ratio_a * eta / u +
          ratio_b * eta / u^2 +
          (ratio_b - 1.0) * log1p(-eta)

    ahc = c.mb * ahs
    for i in eachindex(c.x)
        h = 0.5 * c.d[i] * c.q2 / c.q3
        gminus1 = eta / u + 3.0 * h * eta / u^2 +
                  2.0 * h^2 * eta^2 / u^3
        ahc -= c.x[i] * (c.m[i] - 1.0) * log1p(gminus1)
    end

    c1 = inv(1.0 + c.mb * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - c.mb) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u * (2.0 - eta))^2)
    number_density_A3 = eta / c.q3
    adisp = -2.0 * pi * number_density_A3 * _poly(c.a, eta) * c.order1 -
             pi * number_density_A3 * c.mb * c1 * _poly(c.b, eta) * c.order2
    return ahc + adisp
end

function _mechanical(eta::Float64, c)
    a = _helmholtz(Jet(eta, 1.0, 0.0), c)
    z = 1.0 + eta * a.first
    pressure = c.scale * eta * z
    slope = c.scale * (1.0 + 2.0 * eta * a.first + eta^2 * a.second)
    return (P=pressure, Z=z, a=a.value, dP=slope,
            da=a.first, d2a=a.second)
end

function _bisect_slope(c, lo, hi)
    flo = _mechanical(lo, c).dP
    for iteration in 1:80
        mid = (lo + hi) / 2.0
        fm = _mechanical(mid, c).dP
        if fm == 0.0 || hi - lo <= 8.0 * eps(Float64) * max(mid, 1.0e-12)
            return mid
        end
        if signbit(flo) != signbit(fm)
            hi = mid
        else
            lo = mid
            flo = fm
        end
    end
    return (lo + hi) / 2.0
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for iteration in 1:48
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

function _distinct_sorted(values)
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) ||
           abs(v - result[end]) > 2.0e-12 * max(abs(v), 1.0e-6)
            push!(result, v)
        end
    end
    return result
end

# Find turning points first, then solve on mechanically stable intervals.
# Local slope minima are refined to detect narrow near-critical loops that
# could otherwise fit between two grid points.
function _stationary(c)
    grid = vcat([0.0],
                exp.(collect(range(log(1.0e-12), log(0.02), length=100))),
                collect(range(0.02, ETA_MAX, length=385)))
    grid = unique(sort(grid))
    slopes = [_mechanical(e, c).dP for e in grid]
    turns = Float64[]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0.0
            push!(turns, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(turns, _bisect_slope(c, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if slopes[i - 1] > 0.0 && slopes[i] > 0.0 && slopes[i + 1] > 0.0 &&
           slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            minimum_eta = _golden_minimum(e -> _mechanical(e, c).dP,
                                           grid[i - 1], grid[i + 1])
            if _mechanical(minimum_eta, c).dP < 0.0
                push!(turns, _bisect_slope(c, grid[i - 1], minimum_eta))
                push!(turns, _bisect_slope(c, minimum_eta, grid[i + 1]))
            end
        end
    end
    return _distinct_sorted(turns)
end

function _pressure_root(c, pressure, lo, hi)
    tolerance = 1.0e-7 + 2.0e-11 * pressure
    ideal = pressure / c.scale
    eta = lo < ideal < hi ? ideal : (lo + hi) / 2.0
    best_eta = eta
    best_error = Inf
    for iteration in 1:100
        st = _mechanical(eta, c)
        residual = st.P - pressure
        if abs(residual) < best_error
            best_eta, best_error = eta, abs(residual)
        end
        abs(residual) <= tolerance && return eta
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        hi <= lo && break
        proposed = eta - residual / st.dP
        margin = 0.02 * (hi - lo)
        if !isfinite(proposed) || proposed <= lo + margin || proposed >= hi - margin
            proposed = (lo + hi) / 2.0
        end
        proposed == eta && break
        eta = proposed
    end
    return best_eta
end

function _roots(c, pressure, turns=_stationary(c))
    cuts = vcat([0.0], turns, [ETA_MAX])
    roots = Float64[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        hi > lo || continue
        _mechanical((lo + hi) / 2.0, c).dP > 0.0 || continue
        pl = _mechanical(lo, c).P
        ph = _mechanical(hi, c).P
        if pl <= pressure <= ph
            eta = _pressure_root(c, pressure, lo, hi)
            st = _mechanical(eta, c)
            if st.dP > 0.0 && st.Z > 0.0 &&
               abs(st.P - pressure) <= max(2.0e-6, 1.0e-8 * pressure)
                push!(roots, eta)
            end
        end
    end
    return _distinct_sorted(roots)
end

function _gibbs_reduced(eta, c)
    st = _mechanical(eta, c)
    return st.a + st.Z - 1.0 - log(st.Z)
end

function _lnphi(v, eta, c)
    st = _mechanical(eta, c)
    st.Z > 0.0 || return fill(NaN, length(v.x))
    common = st.a + st.Z - 1.0 - log(st.Z)
    length(v.x) == 1 && return [common]
    rho = eta / (NUMBER_DENSITY_FACTOR * c.q3)
    derivative = zeros(length(v.x))
    for i in eachindex(v.x)
        xp = ComplexF64.(v.x)
        xp[i] += complex(0.0, COMPLEX_STEP)
        cp = _prepare(v.T, xp, v.m, v.sigma, v.epsilon, v.kij)
        ap = _helmholtz(rho * NUMBER_DENSITY_FACTOR * cp.q3, cp)
        derivative[i] = imag(ap) / COMPLEX_STEP
    end
    average = sum(v.x .* derivative)
    return [common + derivative[i] - average for i in eachindex(v.x)]
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
            Gres_J_mol=NaN, lnphi=fill(NaN, n), P_Pa=NaN,
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT pressure at fixed molar density.
Zero density is supported. Negative pressure on an unstable isotherm is
returned as a valid EOS evaluation. Invalid packing fractions are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    v = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _prepare(v)
    eta = rho * NUMBER_DENSITY_FACTOR * c.q3
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported fluid domain"))
    st = _mechanical(eta, c)
    success = all(isfinite, (st.P, st.Z, st.a, st.dP))
    return (P_Pa=st.P, Z=st.Z, Ares_J_mol=R * v.T * st.a,
            eta=eta, dP_drho=st.dP * NUMBER_DENSITY_FACTOR * c.q3,
            converged=success,
            message=success ? "evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Choose the lowest-density, highest-density, or minimum-Gibbs mechanically
stable root for phase "vapor", "liquid", or "stable", respectively.

Sres_J_mol_K uses the supplied public table's fixed-density ideal-gas
reference. Sres_PT_J_mol_K supplies the pressure-reference residual entropy
of Appendix A.48. All other reported quantities use their standard
residual definitions.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    v = _validate(T_K, x, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    pressure = _positive(P_Pa, "pressure")
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(v)
    roots = _roots(c, pressure)
    isempty(roots) &&
        return _state_failure(length(v.x), "no converged mechanically stable density root")

    eta = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    else
        roots[argmin([_gibbs_reduced(e, c) for e in roots])]
    end

    st = _mechanical(eta, c)
    rho = eta / (NUMBER_DENSITY_FACTOR * c.q3)
    cp = _prepare(complex(v.T, COMPLEX_STEP), v.x, v.m,
                  v.sigma, v.epsilon, v.kij)
    temperature_derivative =
        imag(_helmholtz(rho * NUMBER_DENSITY_FACTOR * cp.q3, cp)) / COMPLEX_STEP
    ares = R * v.T * st.a
    hres = R * v.T * (-v.T * temperature_derivative + st.Z - 1.0)
    sres = R * (-v.T * temperature_derivative - st.a)
    sres_pt = sres + R * log(st.Z)
    gres = R * v.T * (st.a + st.Z - 1.0 - log(st.Z))
    lnphi = _lnphi(v, eta, c)
    success = all(isfinite, (rho, st.Z, ares, hres, sres, sres_pt, gres)) &&
              all(isfinite, lnphi)
    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(v.x .* v.mass) / 1000.0,
            Z=st.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_PT_J_mol_K=sres_pt,
            Gres_J_mol=gres, lnphi=lnphi, P_Pa=st.P, eta=eta,
            dP_drho=st.dP * NUMBER_DENSITY_FACTOR * c.q3,
            density_root_count=length(roots), converged=success,
            message=success ? "converged" : "nonfinite thermodynamic result")
end

include("equilibrium.jl")

end