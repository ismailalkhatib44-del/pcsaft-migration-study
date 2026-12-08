module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = 0.74048

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const B_COEFF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

# A scalar forward derivative. This supplies exact first derivatives of
# the implemented expressions without a third-party AD dependency.
struct Dual <: Real
    value::Float64
    derivative::Float64
end

Base.zero(::Dual) = Dual(0.0, 0.0)
Base.one(::Dual) = Dual(1.0, 0.0)

Base.:+(a::Dual, b::Dual) =
    Dual(a.value + b.value, a.derivative + b.derivative)
Base.:+(a::Dual, b::Real) =
    Dual(a.value + Float64(b), a.derivative)
Base.:+(a::Real, b::Dual) = b + a

Base.:-(a::Dual) = Dual(-a.value, -a.derivative)
Base.:-(a::Dual, b::Dual) =
    Dual(a.value - b.value, a.derivative - b.derivative)
Base.:-(a::Dual, b::Real) =
    Dual(a.value - Float64(b), a.derivative)
Base.:-(a::Real, b::Dual) =
    Dual(Float64(a) - b.value, -b.derivative)

Base.:*(a::Dual, b::Dual) =
    Dual(a.value * b.value,
         a.derivative * b.value + a.value * b.derivative)
Base.:*(a::Dual, b::Real) =
    Dual(a.value * Float64(b), a.derivative * Float64(b))
Base.:*(a::Real, b::Dual) = b * a

Base.:/(a::Dual, b::Dual) =
    Dual(a.value / b.value,
         (a.derivative - (a.value / b.value) * b.derivative) / b.value)
Base.:/(a::Dual, b::Real) =
    Dual(a.value / Float64(b), a.derivative / Float64(b))
Base.:/(a::Real, b::Dual) =
    Dual(Float64(a) / b.value,
         -Float64(a) * b.derivative / b.value^2)

function Base.:^(a::Dual, n::Integer)
    n == 0 && return Dual(1.0, 0.0)
    return Dual(a.value^n, n * a.value^(n - 1) * a.derivative)
end

Base.exp(a::Dual) = begin
    v = exp(a.value)
    Dual(v, v * a.derivative)
end
Base.log(a::Dual) = Dual(log(a.value), a.derivative / a.value)
Base.log1p(a::Dual) =
    Dual(log1p(a.value), a.derivative / (1.0 + a.value))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive_scalar(v, name)
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _prepare(T, x, m, sigma, epsilon, kij)
    temperature = _positive_scalar(T, "T_K")
    xv = Float64.(collect(x))
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    all(isfinite, xv) && all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sx = sum(xv)
    sx > 0.0 && isapprox(sx, 1.0; atol=1e-8, rtol=1e-8) ||
        throw(ArgumentError("composition must sum to one"))
    xv ./= sx

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    for (name, values) in (("m", mv), ("sigma_A", sv), ("epsilon_K", ev))
        length(values) == n ||
            throw(ArgumentError("$name has an incompatible length"))
        all(isfinite, values) && all(v -> v > 0.0, values) ||
            throw(ArgumentError("$name must contain finite positive values"))
    end

    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:n
            isapprox(kv[i, j], kv[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kv = (kv + transpose(kv)) / 2.0
    for i in 1:n
        kv[i, i] = 0.0
    end
    return temperature, xv, Parameters(mv, sv, ev, kv)
end

function _masses(molar_mass, n)
    mw = Float64.(collect(molar_mass))
    length(mw) == n ||
        throw(ArgumentError("molar_mass_g_mol has an incompatible length"))
    all(isfinite, mw) && all(v -> v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return mw
end

function _density_factor(T, x, p::Parameters)
    moment3 = 0.0
    for i in eachindex(x)
        d = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        moment3 += x[i] * p.m[i] * d^3
    end
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR * moment3
end

# Returns I and d(eta*I)/deta using Horner evaluation.
function _integral(eta, mbar, table)
    w1 = (mbar - 1.0) / mbar
    w2 = w1 * (mbar - 2.0) / mbar
    integral = zero(eta + mbar)
    derivative = zero(eta + mbar)
    for index in 7:-1:1
        row = table[index]
        coefficient = row[1] + w1 * row[2] + w2 * row[3]
        integral = integral * eta + coefficient
        derivative = derivative * eta + index * coefficient
    end
    return integral, derivative
end

# T in K, rho in mol/m^3; internal diameters in angstrom.
# x is deliberately not normalized here: composition derivatives must be
# taken with the other mole fractions held independent (Appendix A.33).
function _eos(T, rho, x, p::Parameters)
    n = length(x)
    seed = zero(T + rho + x[1])
    moment0 = seed
    moment1 = seed
    moment2 = seed
    moment3 = seed

    diameter = [
        p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        for i in 1:n
    ]

    for i in 1:n
        weight = x[i] * p.m[i]
        d = diameter[i]
        moment0 += weight
        moment1 += weight * d
        moment2 += weight * d^2
        moment3 += weight * d^3
    end

    mbar = moment0
    number_density = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * number_density * moment3
    q = 1.0 - eta
    zeta2 = eta * moment2 / moment3

    # Algebraic rearrangement of A.6 avoiding divisions by density.
    u = moment1 * moment2 / (moment0 * moment3)
    v = moment2^3 / (moment0 * moment3^2)
    ahs = 3.0 * u * eta / q +
          v * eta / q^2 +
          (v - 1.0) * log1p(-eta)

    zhs = eta / q +
          3.0 * u * eta / q^2 +
          v * eta^2 * (3.0 - eta) / q^3

    ahc = mbar * ahs
    zhc = mbar * zhs
    for i in 1:n
        contact_distance = diameter[i] / 2.0
        g = 1.0 / q +
            contact_distance * 3.0 * zeta2 / q^2 +
            contact_distance^2 * 2.0 * zeta2^2 / q^3
        rho_g_rho = eta / q^2 +
            contact_distance * (
                3.0 * zeta2 / q^2 +
                6.0 * zeta2 * eta / q^3
            ) +
            contact_distance^2 * (
                4.0 * zeta2^2 / q^3 +
                6.0 * zeta2^2 * eta / q^4
            )
        chain_weight = x[i] * (p.m[i] - 1.0)
        ahc -= chain_weight * log(g)
        zhc -= chain_weight * rho_g_rho / g
    end

    s1 = seed
    s2 = seed
    for i in 1:n, j in 1:n
        sigma_ij = (p.sigma[i] + p.sigma[j]) / 2.0
        epsilon_ij = sqrt(p.epsilon[i] * p.epsilon[j]) *
                     (1.0 - p.kij[i, j])
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigma_ij^3
        reduced_energy = epsilon_ij / T
        s1 += weight * reduced_energy
        s2 += weight * reduced_energy^2
    end

    i1, j1 = _integral(eta, mbar, A_COEFF)
    i2, j2 = _integral(eta, mbar, B_COEFF)

    repulsion1 = (8.0 * eta - 2.0 * eta^2) / q^4
    repulsion2 = (
        20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4
    ) / (q^2 * (2.0 - eta)^2)
    c1 = 1.0 / (
        1.0 + mbar * repulsion1 + (1.0 - mbar) * repulsion2
    )
    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q^3 * (2.0 - eta)^3)
    )

    adisp = -2.0 * pi * number_density * i1 * s1 -
            pi * number_density * mbar * c1 * i2 * s2
    zdisp = -2.0 * pi * number_density * j1 * s1 -
            pi * number_density * mbar *
            (c1 * j2 + c2 * eta * i2) * s2

    a = ahc + adisp
    z = 1.0 + zhc + zdisp
    pressure = rho * R * T * z
    return (a=a, Z=z, P=pressure, eta=eta, ahc=ahc, adisp=adisp)
end

function _slope(T, rho, x, p)
    return _eos(T, Dual(rho, 1.0), x, p).P.derivative
end

# Reduced residual chemical potentials. Unlike ln(phi), these are also
# defined during Newton iterations at densities with negative pressure.
function _chemical(T, rho, x, p)
    state = _eos(T, rho, x, p)
    n = length(x)
    ax = Vector{Float64}(undef, n)
    for k in 1:n
        xd = [Dual(x[j], j == k ? 1.0 : 0.0) for j in 1:n]
        ax[k] = _eos(T, rho, xd, p).a.derivative
    end
    average = dot(x, ax)
    mu = [state.a + state.Z - 1.0 + ax[k] - average for k in 1:n]
    return (a=state.a, Z=state.Z, P=state.P, mu=mu)
end

function _bisect(fun, lo, hi; ftol=0.0)
    flo = fun(lo)
    fhi = fun(hi)
    isfinite(flo) && isfinite(fhi) || return NaN
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) || return NaN

    for iteration in 1:100
        mid = lo + (hi - lo) / 2.0
        fm = fun(mid)
        isfinite(fm) || return NaN
        abs(fm) <= ftol && return mid
        if mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return lo + (hi - lo) / 2.0
end

# Locate pressure extrema first, then solve on monotonic intervals.
# This also finds coexistence branches when a pressure scan alone could
# skip a narrow interval between nearby roots.
function _density_roots(T, pressure, x, p)
    factor = _density_factor(T, x, p)
    isfinite(factor) && factor > 0.0 || return Float64[]

    pressure_eta(eta) = _eos(T, eta / factor, x, p).P
    slope_eta(eta) =
        _eos(T, Dual(eta / factor, 1.0 / factor), x, p).P.derivative

    grid = Float64[0.0]
    for j in 0:80
        push!(grid, 10.0^(-12.0 + j / 80.0 * (log10(0.04) + 12.0)))
    end
    for j in 1:640
        push!(grid, ETA_MAX * j / 640.0)
    end
    sort!(grid)
    unique!(grid)

    extrema = Float64[]
    previous_eta = grid[1]
    previous_slope = slope_eta(previous_eta)
    for eta in grid[2:end]
        current_slope = slope_eta(eta)
        if isfinite(previous_slope) && isfinite(current_slope)
            if current_slope == 0.0
                push!(extrema, eta)
            elseif previous_slope != 0.0 &&
                   signbit(previous_slope) != signbit(current_slope)
                stationary = _bisect(slope_eta, previous_eta, eta)
                isfinite(stationary) && push!(extrema, stationary)
            end
        end
        previous_eta = eta
        previous_slope = current_slope
    end

    boundaries = sort!(unique!(vcat([0.0], extrema, [ETA_MAX])))
    roots = Float64[]
    for j in 1:(length(boundaries) - 1)
        lo = boundaries[j]
        hi = boundaries[j + 1]
        flo = pressure_eta(lo) - pressure
        fhi = pressure_eta(hi) - pressure
        isfinite(flo) && isfinite(fhi) || continue
        if flo == 0.0 || fhi == 0.0 || signbit(flo) != signbit(fhi)
            eta = _bisect(
                e -> pressure_eta(e) - pressure,
                lo, hi; ftol=1e-11 * max(pressure, 1.0)
            )
            isfinite(eta) && eta > 0.0 || continue
            rho = eta / factor
            slope = _slope(T, rho, x, p)
            residual = abs(pressure_eta(eta) - pressure) /
                       max(pressure, 1.0)
            if isfinite(slope) && slope > 0.0 && residual <= 2e-8
                if all(r -> abs(r - rho) > 1e-8 * max(rho, r, 1.0), roots)
                    push!(roots, rho)
                end
            end
        end
    end
    sort!(roots)
    return roots
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_TP_J_mol=NaN,
        lnphi=fill(NaN, n), phi=fill(NaN, n),
        converged=false, message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at specified molar density.
Zero density is permitted and returns the ideal-gas limiting values.
Densities beyond the admissible packing interval are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    eta = rho * _density_factor(T, xv, p)
    eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds $ETA_MAX"))

    state = _eos(T, rho, xv, p)
    ok = all(isfinite, (state.P, state.Z, state.a))
    return (
        P_Pa=state.P, Z=state.Z, Ares_J_mol=R * T * state.a,
        converged=ok,
        message=ok ? "evaluated" : "nonfinite EOS evaluation"
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root.
`phase` is "stable", "vapor", or "liquid". Stable minimizes residual
Gibbs energy among density roots at the specified composition.

The required Sres output uses the T,rho residual convention of the
supplied public reference. Sres_TP_J_mol_K also supplies the T,P convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive_scalar(P_Pa, "P_Pa")
    mw = _masses(molar_mass_g_mol, length(xv))
    selection = lowercase(string(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, pressure, xv, p)
    isempty(roots) &&
        return _state_failure(length(xv), "no mechanically stable density root")

    rho = if selection == "vapor"
        first(roots)
    elseif selection == "liquid"
        last(roots)
    else
        gibbs = [
            begin
                e = _eos(T, r, xv, p)
                e.a + e.Z - 1.0 - log(e.Z)
            end for r in roots
        ]
        roots[argmin(gibbs)]
    end

    e = _chemical(T, rho, xv, p)
    e.Z > 0.0 ||
        return _state_failure(length(xv), "selected root has nonpositive Z")
    aT = _eos(Dual(T, 1.0), rho, xv, p).a.derivative
    lnphi = e.mu .- log(e.Z)
    hres = R * T * (-T * aT + e.Z - 1.0)
    sres_rho = -R * (e.a + T * aT)
    sres_tp = sres_rho + R * log(e.Z)
    gres_tp = R * T * (e.a + e.Z - 1.0 - log(e.Z))
    residual = abs(e.P - pressure) / max(pressure, 1.0)
    ok = residual <= 2e-8 &&
         all(isfinite, (rho, e.Z, e.a, hres, sres_rho, sres_tp, gres_tp)) &&
         all(isfinite, lnphi)

    ok || return _state_failure(length(xv), "state evaluation failed verification")
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * dot(xv, mw) / 1000.0,
        Z=e.Z,
        Ares_J_mol=R * T * e.a,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres_rho,
        Sres_TP_J_mol_K=sres_tp,
        Gres_TP_J_mol=gres_tp,
        lnphi=lnphi,
        phi=exp.(lnphi),
        pressure_residual=residual,
        density_roots_mol_m3=roots,
        converged=true,
        message="converged"
    )
end

function _sigmoid(t)
    if t >= 0.0
        return 1.0 / (1.0 + exp(-t))
    else
        a = exp(t)
        return a / (1.0 + a)
    end
end

_logit(y) = log(y) - log1p(-y)

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

# Critical-property/Wilson-like estimates used solely to initialize the
# nonlinear solve. No estimated property enters the final EOS solution.
function _initial_bubble_guess(T, x, p)
    log_ps = Vector{Float64}(undef, 2)
    for i in 1:2
        tc = p.epsilon[i] * (0.75 + 0.5 * p.m[i])
        pure_x = [j == i ? 1.0 : 0.0 for j in 1:2]
        factor = _density_factor(tc, pure_x, p)
        pc = 0.04 * R * tc / factor
        omega = max(0.0, 0.1 * (p.m[i] - 1.0))
        log_ps[i] = clamp(
            log(pc) + 5.37 * (1.0 + omega) * (1.0 - tc / T),
            -60.0, 40.0
        )
    end

    active = findall(v -> v > 0.0, x)
    log_weights = [log(x[i]) + log_ps[i] for i in active]
    shift = maximum(log_weights)
    weights = exp.(log_weights .- shift)
    total = sum(weights)
    pressure = max(exp(shift) * total, 1e-8)
    y = zeros(2)
    for (j, i) in enumerate(active)
        y[i] = weights[j] / total
    end
    if length(active) == 2
        y1 = clamp(y[1], 1e-10, 1.0 - 1e-10)
        y = [y1, 1.0 - y1]
    end
    return pressure, y, log_ps
end

function _bubble_variables(rho_l, rho_v, y, interior)
    if interior
        return [log(rho_l), log(rho_v), _logit(y[1])]
    else
        return [log(rho_l), log(rho_v)]
    end
end

function _bubble_decode(u, x, interior)
    rho_l = exp(u[1])
    rho_v = exp(u[2])
    y = if interior
        y1 = _sigmoid(u[3])
        [y1, 1.0 - y1]
    else
        copy(x)
    end
    return rho_l, rho_v, y
end

function _bubble_residual(u, T, x, p, interior, active, pressure_scale)
    all(isfinite, u) || return nothing
    maximum(abs, u[1:2]) <= 700.0 || return nothing
    rho_l, rho_v, y = _bubble_decode(u, x, interior)
    isfinite(rho_l) && isfinite(rho_v) &&
        rho_l > rho_v * (1.0 + 1e-6) && rho_v > 0.0 || return nothing
    all(i -> y[i] > 0.0, active) || return nothing
    rho_l * _density_factor(T, x, p) < ETA_MAX || return nothing
    rho_v * _density_factor(T, y, p) < ETA_MAX || return nothing

    liquid = _chemical(T, rho_l, x, p)
    vapor = _chemical(T, rho_v, y, p)
    f = Float64[(liquid.P - vapor.P) / pressure_scale]
    log_density_ratio = log(rho_l) - log(rho_v)
    for i in active
        push!(f, log(x[i]) - log(y[i]) + log_density_ratio +
                 liquid.mu[i] - vapor.mu[i])
    end
    all(isfinite, f) || return nothing
    return f
end

# Damped Newton with central numerical derivatives of the coexistence
# residual. EOS and chemical potentials inside that residual use exact
# first derivatives. No numerical differentiation is used for caloric data.
function _newton_coexistence(initial, residual)
    u = copy(initial)
    f = residual(u)
    f === nothing && return nothing

    for iteration in 1:100
        maximum(abs, f) <= 1e-10 && return u
        n = length(u)
        jacobian = Matrix{Float64}(undef, n, n)
        h = 1e-5
        for j in 1:n
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            fp = residual(up)
            fm = residual(um)
            if fp !== nothing && fm !== nothing
                jacobian[:, j] = (fp .- fm) ./ (2.0 * h)
            elseif fp !== nothing
                jacobian[:, j] = (fp .- f) ./ h
            elseif fm !== nothing
                jacobian[:, j] = (f .- fm) ./ h
            else
                return nothing
            end
        end

        step = try
            jacobian \ (-f)
        catch err
            err isa InterruptException && rethrow()
            return nothing
        end
        all(isfinite, step) || return nothing
        largest_step = maximum(abs, step)
        if largest_step > 2.0
            step .*= 2.0 / largest_step
        end

        merit = dot(f, f)
        alpha = 1.0
        accepted = false
        for trial in 1:25
            candidate = u .+ alpha .* step
            fc = residual(candidate)
            if fc !== nothing &&
               dot(fc, fc) < merit * (1.0 - 1e-4 * alpha)
                u = candidate
                f = fc
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _verify_bubble(u, T, x, p, interior, active)
    rho_l, rho_v, y = _bubble_decode(u, x, interior)
    rho_l > rho_v * (1.0 + 1e-4) || return nothing
    liquid = _chemical(T, rho_l, x, p)
    vapor = _chemical(T, rho_v, y, p)
    liquid.P > 0.0 && vapor.P > 0.0 || return nothing
    pressure = (liquid.P + vapor.P) / 2.0
    isfinite(pressure) || return nothing

    pressure_error = abs(liquid.P - vapor.P) / pressure
    fugacity_error = maximum([
        abs(log(x[i]) - log(y[i]) + log(rho_l / rho_v) +
            liquid.mu[i] - vapor.mu[i])
        for i in active
    ])
    pressure_error <= 5e-8 && fugacity_error <= 5e-8 || return nothing
    _slope(T, rho_l, x, p) > 0.0 || return nothing
    _slope(T, rho_v, y, p) > 0.0 || return nothing

    # Verify that Newton reached the specified liquid and vapor branches.
    roots_l = _density_roots(T, pressure, x, p)
    roots_v = _density_roots(T, pressure, y, p)
    isempty(roots_l) && return nothing
    isempty(roots_v) && return nothing
    abs(last(roots_l) - rho_l) / rho_l <= 2e-6 || return nothing
    abs(first(roots_v) - rho_v) / rho_v <= 2e-6 || return nothing

    lnphi_l = liquid.mu .- log(liquid.Z)
    lnphi_v = vapor.mu .- log(vapor.Z)
    return (
        P_Pa=pressure,
        y_vapor=y ./ sum(y),
        rho_liquid_mol_m3=rho_l,
        rho_vapor_mol_m3=rho_v,
        lnphi_liquid=lnphi_l,
        lnphi_vapor=lnphi_v,
        pressure_residual=pressure_error,
        fugacity_residual=fugacity_error,
        converged=true,
        message="converged"
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary vapor-liquid coexistence at specified liquid
composition. Endpoint compositions are treated as pure-fluid saturation.
A successful result requires positive equal pressures, component fugacity
equality, mechanically stable branches, and distinct phase densities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)

    active = findall(v -> v > 0.0, x)
    interior = length(active) == 2
    pressure0, y0, log_ps = _initial_bubble_guess(T, x, p)
    factor_l = _density_factor(T, x, p)
    pressure_scale = max(pressure0, 1.0)
    initial_states = Vector{Vector{Float64}}()

    # Starts obtained by separate density inversion at estimated pressures.
    for multiplier in (1.0, 0.6, 1.6)
        trial_pressure = pressure0 * multiplier
        roots_l = _density_roots(T, trial_pressure, x, p)
        roots_v = _density_roots(T, trial_pressure, y0, p)
        factor_v = _density_factor(T, y0, p)
        rho_l = if !isempty(roots_l) && last(roots_l) * factor_l > 0.15
            last(roots_l)
        else
            0.4 / factor_l
        end
        rho_v = if !isempty(roots_v) && first(roots_v) * factor_v < 0.2
            first(roots_v)
        else
            min(trial_pressure / (R * T), 0.08 / factor_v)
        end
        rho_v = max(rho_v, 1e-12)
        if rho_l > rho_v * (1.0 + 1e-6)
            push!(initial_states, _bubble_variables(rho_l, rho_v, y0, interior))
        end
    end

    # Additional packing-fraction starts avoid dependence on the quality
    # of the critical-property initialization, including near spinodals.
    vapor_seeds = Vector{Vector{Float64}}()
    push!(vapor_seeds, y0)
    if interior
        volatile = argmax(log_ps)
        rich = volatile == 1 ? [0.98, 0.02] : [0.02, 0.98]
        push!(vapor_seeds, rich)
    end
    for yseed in vapor_seeds
        factor_v = _density_factor(T, yseed, p)
        for eta_l in (0.4, 0.3, 0.5, 0.2), eta_v in (0.005, 0.04, 0.12)
            rho_l = eta_l / factor_l
            rho_v = eta_v / factor_v
            if rho_l > rho_v * (1.0 + 1e-6)
                push!(initial_states,
                      _bubble_variables(rho_l, rho_v, yseed, interior))
            end
        end
    end

    residual(u) =
        _bubble_residual(u, T, x, p, interior, active, pressure_scale)
    for initial in initial_states
        solution = _newton_coexistence(initial, residual)
        solution === nothing && continue
        result = _verify_bubble(solution, T, x, p, interior, active)
        result !== nothing && return result
    end

    return _bubble_failure(
        "no verified distinct vapor-liquid coexistence solution found"
    )
end

end