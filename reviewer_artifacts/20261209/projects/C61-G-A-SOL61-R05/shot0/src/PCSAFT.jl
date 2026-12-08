module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_FACTOR = N_A * 1e-30
const MAX_ETA = pi / (3 * sqrt(2.0)) - 1e-9

# Gross's full-precision coefficients. The factors in BP are intentional:
# they reconstruct the coefficients of I2, as in the supplied Fortran.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

# A small internal forward-mode differentiator. Each invocation carries one
# independent derivative. No external AD package or numerical thermodynamic
# derivative is needed for temperature, composition, or pressure slopes.
struct Tangent <: Real
    value::Float64
    derivative::Float64
end

Base.zero(::Type{Tangent}) = Tangent(0.0, 0.0)
Base.zero(::Tangent) = Tangent(0.0, 0.0)
Base.one(::Type{Tangent}) = Tangent(1.0, 0.0)
Base.one(::Tangent) = Tangent(1.0, 0.0)

Base.:+(a::Tangent, b::Tangent) =
    Tangent(a.value + b.value, a.derivative + b.derivative)
Base.:+(a::Tangent, b::Real) = Tangent(a.value + b, a.derivative)
Base.:+(a::Real, b::Tangent) = b + a

Base.:-(a::Tangent) = Tangent(-a.value, -a.derivative)
Base.:-(a::Tangent, b::Tangent) =
    Tangent(a.value - b.value, a.derivative - b.derivative)
Base.:-(a::Tangent, b::Real) = Tangent(a.value - b, a.derivative)
Base.:-(a::Real, b::Tangent) = Tangent(a - b.value, -b.derivative)

Base.:*(a::Tangent, b::Tangent) =
    Tangent(a.value * b.value,
            a.derivative * b.value + a.value * b.derivative)
Base.:*(a::Tangent, b::Real) = Tangent(a.value * b, a.derivative * b)
Base.:*(a::Real, b::Tangent) = b * a

Base.:/(a::Tangent, b::Tangent) =
    Tangent(a.value / b.value,
            (a.derivative - (a.value / b.value) * b.derivative) / b.value)
Base.:/(a::Tangent, b::Real) = Tangent(a.value / b, a.derivative / b)
Base.:/(a::Real, b::Tangent) =
    Tangent(a / b.value, -(a / b.value) * b.derivative / b.value)

function Base.:^(a::Tangent, n::Integer)
    n == 0 && return Tangent(1.0, 0.0)
    n == 1 && return a
    return Tangent(a.value^n, n * a.value^(n - 1) * a.derivative)
end

function Base.exp(a::Tangent)
    v = exp(a.value)
    return Tangent(v, v * a.derivative)
end
Base.log(a::Tangent) = Tangent(log(a.value), a.derivative / a.value)
Base.log1p(a::Tangent) =
    Tangent(log1p(a.value), a.derivative / (1 + a.value))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function _build_model(m, sigma, epsilon, kij)
    n = length(m)
    sigma3 = Matrix{Float64}(undef, n, n)
    energy = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        sigma3[i, j] = ((sigma[i] + sigma[j]) / 2)^3
        energy[i, j] =
            sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1 - kij[i, j])
    end
    return Model(copy(m), copy(sigma), copy(epsilon), copy(kij),
                 sigma3, energy)
end

function _inputs(T, x, m, sigma, epsilon, kij)
    T = Float64(T)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be finite and positive, in K"))
    n = length(m)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(x) == n && length(sigma) == n && length(epsilon) == n ||
        throw(ArgumentError("component vectors must have matching lengths"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n-component square matrix"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    kv = Matrix{Float64}(kij)

    all(isfinite, xv) && all(v -> v >= 0, xv) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(xv)
    isfinite(total) && abs(total - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= total

    all(v -> isfinite(v) && v > 0, mv) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0, sv) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v >= 0, ev) ||
        throw(ArgumentError("epsilon/k must be finite and nonnegative"))
    all(isfinite, kv) ||
        throw(ArgumentError("binary interaction parameters must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kv[i, j] - kv[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kv[i, j] + kv[j, i]) / 2
            kv[i, j] = v
            kv[j, i] = v
        end
    end
    return T, xv, _build_model(mv, sv, ev, kv)
end

function _masses(mass, n)
    length(mass) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    v = Float64.(collect(mass))
    all(a -> isfinite(a) && a > 0, v) ||
        throw(ArgumentError("molar masses must be finite and positive, in g/mol"))
    return v
end

function _positive_pressure(P)
    v = Float64(P)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("pressure must be finite and positive, in Pa"))
    return v
end

# Preparation deliberately accepts unconstrained composition tangents.
# Only the public entry points normalize compositions.
function _prepare(T, x, model::Model)
    n = length(model.m)
    d = [model.sigma[i] *
         (1 - 0.12 * exp(-3 * model.epsilon[i] / T)) for i in 1:n]
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    q = ntuple(k -> (pi / 6) *
               sum(x[i] * model.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    c = 1 - 1 / mbar
    e = 1 - 2 / mbar
    ap = ntuple(k -> AP[k][1] + c * AP[k][2] + c * e * AP[k][3], 7)
    bp = ntuple(k -> BP[k][1] + c * BP[k][2] + c * e * BP[k][3], 7)
    weights = [x[i] * (1 - model.m[i]) for i in 1:n]
    order1 = sum(x[i] * x[j] * model.m[i] * model.m[j] *
                 model.sigma3[i, j] * model.energy[i, j] / T
                 for i in 1:n for j in 1:n)
    order2 = sum(x[i] * x[j] * model.m[i] * model.m[j] *
                 model.sigma3[i, j] * (model.energy[i, j] / T)^2
                 for i in 1:n for j in 1:n)
    return (d=d, mbar=mbar, q=q, ap=ap, bp=bp, weights=weights,
            order1=order1, order2=order2)
end

function _polynomials(coefficients, eta)
    integral = 0.0
    derivative_eta_integral = 0.0
    for k in 7:-1:1
        integral = integral * eta + coefficients[k]
        derivative_eta_integral =
            derivative_eta_integral * eta + k * coefficients[k]
    end
    return integral, derivative_eta_integral
end

# rho_A is molecular number density in angstrom^-3.
# The ratios below have had their common density factors canceled.
# This gives a well-defined ideal-gas limit, including at rho_A == 0.
function _kernel(pre, rho_A)
    q0, q1, q2, q3 = pre.q
    eta = rho_A * q3
    w = 1 - eta
    z2 = rho_A * q2

    ahs = 3 * rho_A * q1 * q2 / (q0 * w) +
          rho_A * q2^3 / (q3 * q0 * w^2) +
          (q2^3 / (q3^2 * q0) - 1) * log1p(-eta)

    zhs = eta / w + 3 * rho_A * q1 * q2 / (q0 * w^2) +
          rho_A^2 * q2^3 * (3 - eta) / (q0 * w^3)

    ahc = pre.mbar * ahs
    zhc = pre.mbar * zhs
    for i in eachindex(pre.d)
        h = pre.d[i] / 2
        hz2 = h * z2
        g = 1 / w + 3 * hz2 / w^2 + 2 * hz2^2 / w^3
        rho_dg = eta / w^2 + 3 * hz2 * (1 + eta) / w^3 +
                 hz2^2 * (4 + 2 * eta) / w^4
        ahc += pre.weights[i] * log(g)
        zhc += pre.weights[i] * rho_dg / g
    end

    i1, ei1 = _polynomials(pre.ap, eta)
    i2, ei2 = _polynomials(pre.bp, eta)

    c1 = 1 / (1 + pre.mbar * (8 * eta - 2 * eta^2) / w^4 +
              (1 - pre.mbar) *
              (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (w * (2 - eta))^2)
    c2 = -c1^2 *
         (pre.mbar * (-4 * eta^2 + 20 * eta + 8) / w^5 +
          (1 - pre.mbar) *
          (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (w * (2 - eta))^3)

    adisp = -2 * pi * rho_A * i1 * pre.order1 -
             pi * rho_A * pre.mbar * c1 * i2 * pre.order2
    zdisp = -2 * pi * rho_A * ei1 * pre.order1 -
             pi * rho_A * pre.mbar * pre.order2 *
             (c1 * ei2 + c2 * eta * i2)
    return ahc + adisp, 1 + zhc + zdisp
end

function _pressure_eta(pre, T, eta)
    rho_A = eta / pre.q[4]
    _, z = _kernel(pre, rho_A)
    return R * T * (rho_A / NUMBER_FACTOR) * z
end

function _pd(pre, T, eta::Float64)
    p = _pressure_eta(pre, T, Tangent(eta, 1.0))
    return p.value, p.derivative
end

function _stationary(pre, T, lo, hi)
    _, flo = _pd(pre, T, lo)
    for iteration in 1:70
        mid = (lo + hi) / 2
        _, fm = _pd(pre, T, mid)
        if fm == 0 || hi - lo <= 2e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# Locate pressure extrema first, then solve separately on monotone intervals.
# This avoids a Newton initial guess silently choosing an unintended phase.
function _isotherm(pre, T)
    nodes = Float64[0.0]
    append!(nodes, [10.0^e for e in range(-14.0, -2.0; length=65)])
    append!(nodes, collect(range(0.0, MAX_ETA; length=769)))
    nodes = sort!(unique(nodes))
    extrema = Float64[]
    previous = nodes[1]
    _, old = _pd(pre, T, previous)
    for current in nodes[2:end]
        _, new = _pd(pre, T, current)
        if isfinite(old) && isfinite(new)
            if new == 0
                push!(extrema, current)
            elseif old != 0 && signbit(old) != signbit(new)
                push!(extrema, _stationary(pre, T, previous, current))
            end
        end
        previous = current
        old = new
    end
    breaks = Float64[0.0]
    for e in sort!(extrema)
        if e > breaks[end] + 1e-11 && e < MAX_ETA - 1e-11
            push!(breaks, e)
        end
    end
    push!(breaks, MAX_ETA)
    return breaks
end

function _pressure_root(pre, T, P, lo, hi)
    flo = _pressure_eta(pre, T, lo) - P
    fhi = _pressure_eta(pre, T, hi) - P
    tolerance = max(1e-5, 2e-11 * P)
    abs(flo) <= tolerance && return lo
    abs(fhi) <= tolerance && return hi
    signbit(flo) == signbit(fhi) && return NaN
    value = (lo + hi) / 2
    for iteration in 1:140
        p, dp = _pd(pre, T, value)
        f = p - P
        isfinite(f) || return NaN
        abs(f) <= tolerance && return value
        if signbit(f) == signbit(flo)
            lo = value
            flo = f
        else
            hi = value
            fhi = f
        end
        next = value - f / dp
        if !isfinite(next) || !(lo < next < hi)
            next = (lo + hi) / 2
        end
        next == value && break
        value = next
    end
    p, _ = _pd(pre, T, value)
    return abs(p - P) <= max(5e-5, 1e-9 * P) ? value : NaN
end

function _roots(pre, T, P, breaks)
    result = Float64[]
    for i in 1:(length(breaks) - 1)
        lo = breaks[i]
        hi = breaks[i + 1]
        plo = _pressure_eta(pre, T, lo)
        phi = _pressure_eta(pre, T, hi)
        isfinite(plo) && isfinite(phi) || continue
        if min(plo, phi) <= P <= max(plo, phi)
            eta = _pressure_root(pre, T, P, lo, hi)
            if isfinite(eta) && 0 < eta < MAX_ETA
                p, dp = _pd(pre, T, eta)
                if isfinite(dp) && dp > 0 &&
                   abs(p - P) <= max(5e-5, 1e-9 * P)
                    if isempty(result) || abs(eta - result[end]) > 1e-10
                        push!(result, eta)
                    end
                end
            end
        end
    end
    return sort!(result)
end

function _chemical(T, rho, x, model, pre=_prepare(T, x, model))
    rho_A = rho * NUMBER_FACTOR
    a, z = _kernel(pre, rho_A)
    n = length(x)
    ax = Vector{Float64}(undef, n)
    for k in 1:n
        xt = [Tangent(x[j], j == k ? 1.0 : 0.0) for j in 1:n]
        at, _ = _kernel(_prepare(T, xt, model), rho_A)
        ax[k] = at.derivative
    end
    weighted = sum(x[i] * ax[i] for i in 1:n)
    mu = [a + z - 1 + ax[i] - weighted for i in 1:n]
    return (a=a, Z=z, P=R * T * rho * z, mu=mu)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            phi=fill(NaN, n), lnphi=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT isotherm at a specified molar density.
Zero density is allowed and returns the ideal-gas limit. Negative calculated
pressures are retained for admissible densities within a subcritical loop.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    pre = _prepare(T, xv, model)
    eta = rho * NUMBER_FACTOR * pre.q[4]
    eta < MAX_ETA ||
        throw(DomainError(eta, "density exceeds the segment packing limit"))
    a, z = _kernel(pre, rho * NUMBER_FACTOR)
    P = R * T * rho * z
    ok = isfinite(a) && isfinite(z) && isfinite(P)
    return (P_Pa=P, Z=z, Ares_J_mol=R * T * a,
            rho_mol_m3=rho, eta=eta, converged=ok,
            message=ok ? "evaluated" : "nonfinite equation-of-state result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density mechanical root for "vapor", the highest-density
root for "liquid", or the root of minimum residual Gibbs energy for "stable".

Sres_J_mol_K follows the supplied public reference's entropy departure at
equal T and molar volume. Sres_TP_J_mol_K gives the entropy departure at equal
T and P. Their difference is R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_pressure(P_Pa)
    masses = _masses(molar_mass_g_mol, length(xv))
    selected_phase = lowercase(string(phase))
    selected_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    pre = _prepare(T, xv, model)
    roots = _roots(pre, T, P, _isotherm(pre, T))
    isempty(roots) &&
        return _failed_state(length(xv), "no converged mechanical density root")

    eta = roots[1]
    if selected_phase == "liquid"
        eta = roots[end]
    elseif selected_phase == "stable"
        lowest_g = Inf
        for candidate in roots
            a, z = _kernel(pre, candidate / pre.q[4])
            if z > 0
                g = a + z - 1 - log(z)
                if isfinite(g) && g < lowest_g
                    lowest_g = g
                    eta = candidate
                end
            end
        end
    end
    rho = eta / (pre.q[4] * NUMBER_FACTOR)
    data = _chemical(T, rho, xv, model, pre)
    data.Z > 0 ||
        return _failed_state(length(xv), "nonpositive compressibility")

    at, _ = _kernel(_prepare(Tangent(T, 1.0), xv, model),
                     rho * NUMBER_FACTOR)
    aT = at.derivative
    lnphi = data.mu .- log(data.Z)
    phi = exp.(lnphi)
    A = R * T * data.a
    H = R * T * (-T * aT + data.Z - 1)
    SV = R * (-T * aT - data.a)
    SP = SV + R * log(data.Z)
    G = R * T * (data.a + data.Z - 1 - log(data.Z))
    mass_density = rho * sum(xv .* masses) / 1000
    ok = all(isfinite, (rho, data.Z, A, H, SV, SP, G, mass_density)) &&
         all(isfinite, phi) && all(isfinite, lnphi) &&
         abs(data.P - P) <= max(5e-5, 1e-9 * P)
    return (rho_mol_m3=rho, rho_mass_kg_m3=mass_density, Z=data.Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=SV,
            Sres_TP_J_mol_K=SP, Gres_J_mol=G,
            phi=phi, lnphi=lnphi, eta=eta,
            P_calculated_Pa=data.P, pressure_residual=(data.P - P) / P,
            density_roots_mol_m3=roots ./ (pre.q[4] * NUMBER_FACTOR),
            converged=ok,
            message=ok ? "converged" : "nonfinite result or pressure mismatch")
end

function _g_at_eta(pre, eta)
    a, z = _kernel(pre, eta / pre.q[4])
    return a + z - 1 - log(z)
end

# Pure coexistence: pressure roots on both branches, then equal Gibbs energy.
function _pure_saturation(T, model)
    pre = _prepare(T, [1.0], model)
    breaks = _isotherm(pre, T)
    length(breaks) >= 4 || return nothing
    extrema_pressures =
        [_pressure_eta(pre, T, e) for e in breaks[2:end-1]]
    pmax = maximum(extrema_pressures)
    pmin = max(0.0, minimum(extrema_pressures))
    isfinite(pmax) && pmax > 0 || return nothing
    lo = max(pmax * 1e-12, pmin + max(1e-6, 1e-9 * pmax))
    hi = pmax - max(1e-6, 1e-9 * pmax)
    lo < hi || return nothing

    previous_logp = NaN
    previous_f = NaN
    bracket = nothing
    for logp in range(log(lo), log(hi); length=100)
        P = exp(logp)
        roots = _roots(pre, T, P, breaks)
        if length(roots) >= 2
            f = _g_at_eta(pre, roots[end]) - _g_at_eta(pre, roots[1])
            if isfinite(previous_f) &&
               (f == 0 || signbit(f) != signbit(previous_f))
                bracket = (previous_logp, Float64(logp), previous_f)
                break
            end
            previous_logp = logp
            previous_f = f
        end
    end
    bracket === nothing && return nothing
    left, right, fl = bracket
    for iteration in 1:100
        lp = (left + right) / 2
        P = exp(lp)
        roots = _roots(pre, T, P, breaks)
        length(roots) >= 2 || return nothing
        f = _g_at_eta(pre, roots[end]) - _g_at_eta(pre, roots[1])
        if abs(f) < 2e-11 || right - left < 2e-12
            rhoL = roots[end] / (pre.q[4] * NUMBER_FACTOR)
            rhoV = roots[1] / (pre.q[4] * NUMBER_FACTOR)
            rhoL > rhoV * 1.001 || return nothing
            return (P=P, rhoL=rhoL, rhoV=rhoV)
        end
        if signbit(f) == signbit(fl)
            left = lp
            fl = f
        else
            right = lp
        end
    end
    return nothing
end

function _vapor_composition(logit)
    if logit >= 0
        e = exp(-logit)
        return [1 / (1 + e), e / (1 + e)]
    else
        e = exp(logit)
        return [e / (1 + e), 1 / (1 + e)]
    end
end

function _bubble_values(T, x, model, u, preL)
    all(isfinite, u) || return nothing
    abs(u[3]) < 600 || return nothing
    # The ordering prevents convergence to the homogeneous solution.
    u[1] - u[2] > log(1.001) || return nothing
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    isfinite(rhoL) && isfinite(rhoV) && rhoV > 0 || return nothing
    y = _vapor_composition(u[3])
    preV = _prepare(T, y, model)
    etaL = rhoL * NUMBER_FACTOR * preL.q[4]
    etaV = rhoV * NUMBER_FACTOR * preV.q[4]
    0 < etaL < MAX_ETA && 0 < etaV < MAX_ETA || return nothing
    liquid = _chemical(T, rhoL, x, model, preL)
    vapor = _chemical(T, rhoV, y, model, preV)
    f = [
        liquid.Z - vapor.Z * rhoV / rhoL,
        log(x[1]) - log(y[1]) + u[1] - u[2] +
            liquid.mu[1] - vapor.mu[1],
        log(x[2]) - log(y[2]) + u[1] - u[2] +
            liquid.mu[2] - vapor.mu[2],
    ]
    all(isfinite, f) || return nothing
    return (f=f, liquid=liquid, vapor=vapor, y=y,
            rhoL=rhoL, rhoV=rhoV, etaL=etaL, etaV=etaV, preV=preV)
end

function _bubble_candidate(T, x, model, u, values, preL, iteration)
    P = (values.liquid.P + values.vapor.P) / 2
    isfinite(P) && P > 0 || return nothing
    relative_pressure =
        abs(values.liquid.P - values.vapor.P) / P
    relative_pressure < 2e-8 || return nothing
    _, slopeL = _pd(preL, T, values.etaL)
    _, slopeV = _pd(values.preV, T, values.etaV)
    slopeL > 0 && slopeV > 0 || return nothing
    return (P_Pa=P, y_vapor=values.y,
            rho_liquid_mol_m3=values.rhoL,
            rho_vapor_mol_m3=values.rhoV,
            converged=true, equilibrium_residual=maximum(abs.(values.f)),
            pressure_residual=relative_pressure, iterations=iteration,
            u=copy(u))
end

# Newton solves pressure equality and both chemical-potential equalities.
# The numerical Jacobian differentiates this small nonlinear solver, not
# the thermodynamic kernel; thermodynamic derivatives use Tangent above.
function _bubble_newton(T, x, model, seed)
    preL = _prepare(T, x, model)
    u = copy(seed)
    values = _bubble_values(T, x, model, u, preL)
    values === nothing && return nothing
    for iteration in 1:160
        f = values.f
        if maximum(abs.(f)) < 2e-11
            return _bubble_candidate(T, x, model, u, values, preL, iteration)
        end
        J = Matrix{Float64}(undef, 3, 3)
        for j in 1:3
            h = 1e-5
            plus = copy(u)
            minus = copy(u)
            plus[j] += h
            minus[j] -= h
            vp = _bubble_values(T, x, model, plus, preL)
            vm = _bubble_values(T, x, model, minus, preL)
            if vp !== nothing && vm !== nothing
                J[:, j] = (vp.f - vm.f) / (2 * h)
            elseif vp !== nothing
                J[:, j] = (vp.f - f) / h
            elseif vm !== nothing
                J[:, j] = (f - vm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        old_norm = sum(abs2, f)
        accepted = false
        for damping in (0.0, 1e-8, 1e-6, 1e-4, 1e-2, 1.0)
            delta = try
                if damping == 0
                    -(J \ f)
                else
                    -((transpose(J) * J + damping * I) \ (transpose(J) * f))
                end
            catch
                continue
            end
            all(isfinite, delta) || continue
            scale = max(1.0, abs(delta[1]) / 0.5,
                        abs(delta[2]) / 1.0, abs(delta[3]) / 2.0)
            delta ./= scale
            for backtrack in 0:23
                alpha = 2.0^(-backtrack)
                trial = u + alpha * delta
                trial_values = _bubble_values(T, x, model, trial, preL)
                if trial_values !== nothing &&
                   sum(abs2, trial_values.f) <
                   old_norm * (1 - 1e-4 * alpha)
                    u = trial
                    values = trial_values
                    accepted = true
                    break
                end
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_seed(T, x, model, etaL, vapor_scale)
    pre = _prepare(T, x, model)
    rhoL = etaL / (pre.q[4] * NUMBER_FACTOR)
    liquid = _chemical(T, rhoL, x, model, pre)
    logs = [log(x[i]) + liquid.mu[i] for i in 1:2]
    all(isfinite, logs) || return nothing
    largest = maximum(logs)
    logsum = largest + log(sum(exp(v - largest) for v in logs))
    logL = log(rhoL)
    logV = clamp(logL + logsum + log(vapor_scale),
                 logL - 22, logL + log(0.6))
    return [logL, logV, clamp(logs[1] - logs[2], -50.0, 50.0)]
end

function _confirm_bubble(T, x, model, candidate)
    candidate === nothing && return false
    P = candidate.P_Pa
    preL = _prepare(T, x, model)
    preV = _prepare(T, candidate.y_vapor, model)
    rootsL = _roots(preL, T, P, _isotherm(preL, T))
    rootsV = _roots(preV, T, P, _isotherm(preV, T))
    isempty(rootsL) && return false
    isempty(rootsV) && return false
    rhoL = rootsL[end] / (preL.q[4] * NUMBER_FACTOR)
    rhoV = rootsV[1] / (preV.q[4] * NUMBER_FACTOR)
    return abs(rhoL - candidate.rho_liquid_mol_m3) <= 2e-6 * rhoL &&
           abs(rhoV - candidate.rho_vapor_mol_m3) <= 2e-6 * rhoV
end

function _bubble_result(candidate)
    return (P_Pa=candidate.P_Pa, y_vapor=copy(candidate.y_vapor),
            rho_liquid_mol_m3=candidate.rho_liquid_mol_m3,
            rho_vapor_mol_m3=candidate.rho_vapor_mol_m3,
            equilibrium_residual=candidate.equilibrium_residual,
            pressure_residual=candidate.pressure_residual,
            converged=true, message="converged")
end

function _pure_model(model, i)
    return _build_model([model.m[i]], [model.sigma[i]],
                        [model.epsilon[i]], zeros(1, 1))
end

# Composition continuation from a pure subcritical component supplies a
# second initialization route for asymmetric or near-critical mixtures.
function _bubble_continuation(T, target, model)
    anchors = Tuple{Int, Float64, Float64, Float64}[]
    for i in 1:2
        sat = _pure_saturation(T, _pure_model(model, i))
        if sat !== nothing
            push!(anchors, (i, sat.P, sat.rhoL, sat.rhoV))
        end
    end
    sort!(anchors; by=a -> a[2])
    for anchor in anchors
        i, _, rhoL, rhoV = anchor
        start_x1 = i == 1 ? 1.0 : 0.0
        previous_y = [start_x1, 1 - start_x1]
        steps = max(1, ceil(Int, abs(target[1] - start_x1) / 0.04))
        successful = true
        candidate = nothing
        for step in 1:steps
            fraction = step / steps
            x1 = start_x1 + fraction * (target[1] - start_x1)
            xs = [x1, 1 - x1]
            liquid = _chemical(T, rhoL, xs, model)
            vapor = _chemical(T, rhoV, previous_y, model)
            logit = log(xs[1] / xs[2]) +
                    liquid.mu[1] - liquid.mu[2] -
                    vapor.mu[1] + vapor.mu[2]
            seed = [log(rhoL), log(rhoV), clamp(logit, -50.0, 50.0)]
            candidate = _bubble_newton(T, xs, model, seed)
            if candidate === nothing
                for eta in (0.45, 0.50, 0.35, 0.55)
                    alternate = _bubble_seed(T, xs, model, eta, 0.7)
                    alternate === nothing && continue
                    candidate = _bubble_newton(T, xs, model, alternate)
                    candidate !== nothing && break
                end
            end
            if candidate === nothing
                successful = false
                break
            end
            rhoL = candidate.rho_liquid_mol_m3
            rhoV = candidate.rho_vapor_mol_m3
            previous_y = candidate.y_vapor
        end
        if successful && _confirm_bubble(T, target, model, candidate)
            return candidate
        end
    end
    return nothing
end

function _failed_bubble(x, message)
    return (P_Pa=NaN, y_vapor=copy(x), rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find isothermal vapor-liquid coexistence for a binary liquid composition.
Pure inputs and binary endpoints are also supported. An absent or unresolved
two-phase solution returns converged=false; it is never replaced by a
homogeneous solution.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))

    identical = length(x) == 2 &&
                model.m[1] == model.m[2] &&
                model.sigma[1] == model.sigma[2] &&
                model.epsilon[1] == model.epsilon[2] &&
                model.kij[1, 2] == 0
    if length(x) == 1 || any(v -> v == 0, x) || identical
        component = identical ? 1 : argmax(x)
        sat = _pure_saturation(T, _pure_model(model, component))
        sat === nothing &&
            return _failed_bubble(x, "no resolved pure-fluid coexistence")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true, message="converged pure-fluid coexistence")
    end

    for eta in (0.45, 0.50, 0.40, 0.55, 0.35, 0.60)
        for vapor_scale in (0.7, 1.5, 0.25)
            seed = _bubble_seed(T, x, model, eta, vapor_scale)
            seed === nothing && continue
            candidate = _bubble_newton(T, x, model, seed)
            if _confirm_bubble(T, x, model, candidate)
                return _bubble_result(candidate)
            end
        end
    end
    candidate = _bubble_continuation(T, x, model)
    candidate !== nothing && return _bubble_result(candidate)
    return _failed_bubble(x, "no converged distinct vapor-liquid solution")
end

end