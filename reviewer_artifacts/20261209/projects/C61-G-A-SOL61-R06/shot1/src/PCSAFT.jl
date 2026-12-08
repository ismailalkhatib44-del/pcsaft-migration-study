module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_PER_MOLAR = N_A * 1e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1e-8

# Gross's full-precision constants. Each row is (coefficient 0, 1, 2).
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
    (2 * 1.11913959304690, 2 * 0.34975477607218, 2 * -0.12787874908050),
    (3 * -1.33419498282114, 3 * 1.29752244631769, 3 * -3.05195205099107),
    (4 * -5.25089420371162, 4 * -4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, 5 * -7.76088601041257),
    (6 * 34.4252230677698, 6 * -26.9710769414608, 6 * 15.6044623461691),
    (7 * -50.8003365888685, 7 * -23.6010990650801, 7 * -4.23812936930675),
)

# First derivatives of the Helmholtz energy with respect to T, rho, and
# independent mole fractions. These small internal types need no AD package.
struct First
    v::Float64
    g::Vector{Float64}
end

value(a::First) = a.v
value(a::Real) = Float64(a)

function basis(v, i, n)
    g = zeros(n)
    g[i] = 1.0
    return First(Float64(v), g)
end

Base.:+(a::First, b::First) = First(a.v + b.v, a.g + b.g)
Base.:+(a::First, b::Real) = First(a.v + b, copy(a.g))
Base.:+(a::Real, b::First) = b + a
Base.:-(a::First) = First(-a.v, -a.g)
Base.:-(a::First, b::First) = a + (-b)
Base.:-(a::First, b::Real) = a + (-b)
Base.:-(a::Real, b::First) = a + (-b)
Base.:*(a::First, b::First) = First(a.v * b.v, b.v * a.g + a.v * b.g)
Base.:*(a::First, b::Real) = First(a.v * b, a.g * b)
Base.:*(a::Real, b::First) = b * a
Base.inv(a::First) = First(inv(a.v), -a.g / a.v^2)
Base.:/(a::First, b::First) = a * inv(b)
Base.:/(a::First, b::Real) = a * inv(b)
Base.:/(a::Real, b::First) = a * inv(b)

function Base.:^(a::First, p::Integer)
    p == 0 && return First(1.0, zeros(length(a.g)))
    return First(a.v^p, (p * a.v^(p - 1)) * a.g)
end

Base.exp(a::First) = First(exp(a.v), exp(a.v) * a.g)
Base.log(a::First) = First(log(a.v), a.g / a.v)
Base.log1p(a::First) = First(log1p(a.v), a.g / (1 + a.v))

# A univariate second-order jet provides pressure and its density derivative
# without differencing. d and dd are actual derivatives, not Taylor coefficients.
struct Jet
    v::Float64
    d::Float64
    dd::Float64
end

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

function Base.:*(a::Jet, b::Jet)
    return Jet(a.v * b.v,
               a.d * b.v + a.v * b.d,
               a.dd * b.v + 2 * a.d * b.d + a.v * b.dd)
end

Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    return Jet(inv(a.v), -a.d / a.v^2,
               2 * a.d^2 / a.v^3 - a.dd / a.v^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, p::Integer)
    p == 0 && return Jet(1.0, 0.0, 0.0)
    p == 1 && return a
    return Jet(a.v^p,
               p * a.v^(p - 1) * a.d,
               p * a.v^(p - 1) * a.dd +
               p * (p - 1) * a.v^(p - 2) * a.d^2)
end

function Base.log(a::Jet)
    return Jet(log(a.v), a.d / a.v,
               a.dd / a.v - a.d^2 / a.v^2)
end

function Base.log1p(a::Jet)
    q = 1 + a.v
    return Jet(log1p(a.v), a.d / q, a.dd / q - a.d^2 / q^2)
end

function positive_scalar(a, name)
    a isa Real || throw(ArgumentError("$name must be a real scalar"))
    b = Float64(a)
    isfinite(b) && b > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return b
end

function vector_input(a, name)
    a isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, a) ||
        throw(ArgumentError("$name must contain real values"))
    b = Float64.(a)
    all(isfinite, b) || throw(ArgumentError("$name must be finite"))
    return b
end

function inputs(T, x, m, sigma, epsilon, kij)
    T = positive_scalar(T, "temperature")
    x = vector_input(x, "composition")
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    m = vector_input(m, "m")
    sigma = vector_input(sigma, "sigma_A")
    epsilon = vector_input(epsilon, "epsilon_K")
    length(m) == n && length(sigma) == n && length(epsilon) == n ||
        throw(ArgumentError("parameter and composition dimensions must agree"))
    all(v -> v > 0, m) && all(v -> v > 0, sigma) &&
        all(v -> v > 0, epsilon) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    all(v -> v >= 0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(x)
    isapprox(sx, 1.0; atol=1e-8, rtol=1e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    x = x / sx
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real values"))
    kij = Float64.(kij)
    all(isfinite, kij) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kij - transpose(kij))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kij[i, i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))
    kij = (kij + transpose(kij)) / 2
    for i in 1:n
        kij[i, i] = 0.0
    end
    return T, x, (m=m, sigma=sigma, epsilon=epsilon, kij=kij)
end

function masses(M, n)
    M = vector_input(M, "molar_mass_g_mol")
    length(M) == n ||
        throw(ArgumentError("molar mass and composition dimensions must agree"))
    all(v -> v > 0, M) ||
        throw(ArgumentError("molar masses must be positive"))
    return M
end

# This function also accepts First-valued T and mole fractions. Mole fractions
# remain independent during differentiation, as required by Appendix A.33.
function context(T, x, par)
    m, sigma, epsilon, kij = par.m, par.sigma, par.epsilon, par.kij
    n = length(x)
    d = [sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T)) for i in 1:n]
    mb = sum(x[i] * m[i] for i in 1:n)
    moments = ntuple(k -> (pi / 6) *
        sum(x[i] * m[i] * d[i]^(k - 1) for i in 1:n), 4)
    f1 = 1 - 1 / mb
    f2 = f1 * (1 - 2 / mb)
    a = [AP[k][1] + f1 * AP[k][2] + f2 * AP[k][3] for k in 1:7]
    b = [BP[k][1] + f1 * BP[k][2] + f2 * BP[k][3] for k in 1:7]
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 = s1 + weight * (eij / T)
        s2 = s2 + weight * (eij / T)^2
    end
    return (T=T, x=x, m=m, d=d, mb=mb,
            c0=moments[1], c1=moments[2],
            c2=moments[3], c3=moments[4], a=a, b=b, s1=s1, s2=s2)
end

function polynomial(coeff, eta)
    result = coeff[7]
    for k in 6:-1:1
        result = result * eta + coeff[k]
    end
    return result
end

# Dimensionless residual Helmholtz energy Ares/(n R T).
# The hard-sphere expression uses density-independent moment ratios, avoiding
# the removable 0/0 singularities in the printed expression at zero density.
function helmholtz(eta, c)
    q = 1 - eta
    rn = eta / c.c3                   # molecular density in angstrom^-3
    ratio = c.c2^3 / (c.c0 * c.c3^2)
    ahs = 3 * rn * c.c1 * c.c2 / (c.c0 * q) +
          rn * c.c2^3 / (c.c0 * c.c3 * q^2) +
          (ratio - 1) * log1p(-eta)
    ahc = c.mb * ahs
    for i in eachindex(c.x)
        dz = (c.d[i] / 2) * rn * c.c2
        gii = 1 / q + 3 * dz / q^2 + 2 * dz^2 / q^3
        ahc = ahc + c.x[i] * (1 - c.m[i]) * log(gii)
    end
    i1 = polynomial(c.a, eta)
    i2 = polynomial(c.b, eta)
    # Corrected A.11: the whole compressibility expression is inverted.
    c1 = 1 / (1 + c.mb * (8 * eta - 2 * eta^2) / q^4 +
        (1 - c.mb) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (q * (2 - eta))^2)
    adisp = -2 * pi * rn * i1 * c.s1 -
             pi * rn * c.mb * c1 * i2 * c.s2
    return ahc + adisp
end

function pressure_eta(eta::Real, c)
    a = helmholtz(Jet(Float64(eta), 1.0, 0.0), c)
    z = 1 + eta * a.d
    scale = R * c.T / (NUMBER_PER_MOLAR * c.c3)
    p = scale * eta * z
    slope = scale * (1 + 2 * eta * a.d + eta^2 * a.dd)
    return (P=p, Z=z, a=a.v, slope=slope)
end

# Derivatives at fixed external molar density; a_T is therefore at fixed
# molecular density, not fixed packing fraction.
function raw_state(T, rho, x, par)
    n = length(x)
    nd = n + 2
    td = basis(T, 1, nd)
    rd = basis(rho, 2, nd)
    xd = [basis(x[i], i + 2, nd) for i in 1:n]
    c = context(td, xd, par)
    eta = rd * NUMBER_PER_MOLAR * c.c3
    a = helmholtz(eta, c)
    zres = rho * a.g[2]
    z = 1 + zres
    ax = a.g[3:end]
    correction = sum(x[i] * ax[i] for i in 1:n)
    mu = [a.v + zres + ax[i] - correction for i in 1:n]
    return (a=a.v, aT=a.g[1], Z=z, P=R * T * rho * z,
            mu=mu, eta=eta.v)
end

function bisect_spinodal(c, lo, hi)
    flo = pressure_eta(lo, c).slope
    for iteration in 1:65
        mid = (lo + hi) / 2
        fm = pressure_eta(mid, c).slope
        if fm == 0 || mid == lo || mid == hi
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

function refine_pressure_root(c, p, lo, hi)
    flo = pressure_eta(lo, c).P - p
    eta = (lo + hi) / 2
    tolerance = max(1e-8, 1e-11 * p)
    for iteration in 1:110
        r = pressure_eta(eta, c)
        f = r.P - p
        abs(f) <= tolerance && return eta
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
        end
        trial = eta - f / r.slope
        if !isfinite(trial) || trial <= lo || trial >= hi
            trial = (lo + hi) / 2
        end
        if trial == eta
            return eta
        end
        eta = trial
    end
    return eta
end

# Resolve pressure roots between spinodals, rather than choosing the root of
# an unconstrained Newton iteration from one density guess.
function density_roots(c, p)
    grid = vcat(0.0, 10.0 .^ range(-14.0, -2.0; length=100),
                collect(range(0.011, ETA_MAX; length=540)))
    extrema = Float64[0.0]
    previous_eta = grid[1]
    previous_slope = pressure_eta(previous_eta, c).slope
    for eta in grid[2:end]
        slope = pressure_eta(eta, c).slope
        if isfinite(slope) && isfinite(previous_slope)
            if slope == 0
                push!(extrema, eta)
            elseif previous_slope != 0 &&
                   signbit(slope) != signbit(previous_slope)
                push!(extrema, bisect_spinodal(c, previous_eta, eta))
            end
        end
        previous_eta, previous_slope = eta, slope
    end
    push!(extrema, ETA_MAX)
    sort!(extrema)
    roots = Float64[]
    for k in 1:(length(extrema) - 1)
        lo, hi = extrema[k], extrema[k + 1]
        fl = pressure_eta(lo, c).P - p
        fh = pressure_eta(hi, c).P - p
        if fl == 0 && lo > 0
            push!(roots, lo)
        end
        if fl * fh < 0
            eta = refine_pressure_root(c, p, lo, hi)
            r = pressure_eta(eta, c)
            if r.slope > 0 && abs(r.P / p - 1) <= 1e-8
                push!(roots, eta)
            end
        end
        if fh == 0
            push!(roots, hi)
        end
    end
    sort!(roots)
    unique_roots = Float64[]
    for eta in roots
        r = pressure_eta(eta, c)
        if r.slope > 0 && eta > 0 &&
           (isempty(unique_roots) ||
            abs(eta - unique_roots[end]) > 1e-9 * max(eta, 1e-12))
            push!(unique_roots, eta)
        end
    end
    return unique_roots
end

function failed_state(n, reason)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            phi=fill(NaN, n), lnphi=fill(NaN, n),
            converged=false, reason=reason)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT isotherm at a specified molar density.
Zero density is permitted and has Z=1 and Ares=0. A negative calculated
pressure is a valid isotherm value, not a stable positive-pressure state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, x, par = inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = context(T, x, par)
    eta = rho * NUMBER_PER_MOLAR * c.c3
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical domain"))
    r = pressure_eta(eta, c)
    ok = all(isfinite, (r.P, r.Z, r.a, r.slope))
    return (P_Pa=r.P, Z=r.Z, Ares_J_mol=R * T * r.a,
            converged=ok, eta=eta,
            dP_drho_Pa_m3_mol=r.slope * NUMBER_PER_MOLAR * c.c3,
            mechanically_stable=r.slope > 0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density mechanically stable root for "vapor", the highest
for "liquid", or the root of lowest molar Gibbs energy for "stable".
Sres_J_mol_K uses the same-temperature, same-density ideal-gas reference
represented by the supplied public entropy values. Sres_TP_J_mol_K uses
the same-temperature, same-pressure reference of Appendix A.47-A.50.
Hres_J_mol and Gres_J_mol use the latter reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, x, par = inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    p = positive_scalar(P_Pa, "pressure")
    M = masses(molar_mass_g_mol, length(x))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase = lowercase(String(phase))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = context(T, x, par)
    roots = density_roots(c, p)
    isempty(roots) &&
        return failed_state(length(x), "no admissible stable pressure root found")
    index = 1
    if phase == "liquid"
        index = length(roots)
    elseif phase == "stable"
        scores = [begin
            r = pressure_eta(eta, c)
            r.a + r.Z - 1 - log(r.Z)
        end for eta in roots]
        index = argmin(scores)
    end
    eta = roots[index]
    rho = eta / (NUMBER_PER_MOLAR * c.c3)
    s = raw_state(T, rho, x, par)
    if !isfinite(s.Z) || s.Z <= 0
        return failed_state(length(x), "nonpositive compressibility factor")
    end
    lnphi = s.mu .- log(s.Z)
    ares = R * T * s.a
    hres = R * T * (-T * s.aT + s.Z - 1)
    gres = R * T * (s.a + s.Z - 1 - log(s.Z))
    # Appendix A.47 distinguishes the two ideal-gas entropy references:
    # Sres(T,P) = Sres(T,v) + R*log(Z).
    # The supplied public entropy column uses Sres(T,v).
    sres = -R * (T * s.aT + s.a)
    sres_tp = (hres - gres) / T
    pres = s.P / p - 1
    finite = all(isfinite, (rho, s.Z, ares, hres, gres, sres, sres_tp)) &&
             all(isfinite, lnphi)
    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(x .* M) / 1000,
            Z=s.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_TP_J_mol_K=sres_tp,
            Gres_J_mol=gres, lnphi=lnphi, phi=exp.(lnphi),
            P_Pa=s.P, eta=eta, pressure_residual=pres,
            root_count=length(roots), mechanically_stable=true,
            converged=finite && abs(pres) <= 1e-8)
end

function logistic(w)
    if w >= 0
        return 1 / (1 + exp(-w))
    end
    e = exp(w)
    return e / (1 + e)
end

# The bubble residuals equate pressure and total chemical potentials directly
# in density variables. No log(Z) is needed during iteration, so an initial
# liquid trial can have negative pressure without causing a logarithm failure.
function bubble_residual(u, T, x, par, liquid_context)
    n = length(x)
    all(isfinite, u) || return nothing
    -32 < u[1] < log(ETA_MAX) || return nothing
    -32 < u[2] < log(ETA_MAX) || return nothing
    if n == 2
        -32 < u[3] < 32 || return nothing
        y1 = logistic(u[3])
        y = [y1, 1 - y1]
    else
        y = [1.0]
    end
    el, ev = exp(u[1]), exp(u[2])
    vapor_context = context(T, y, par)
    rl = el / (NUMBER_PER_MOLAR * liquid_context.c3)
    rv = ev / (NUMBER_PER_MOLAR * vapor_context.c3)
    rl > 1.001 * rv || return nothing
    sl = raw_state(T, rl, x, par)
    sv = raw_state(T, rv, y, par)
    f = zeros(n + 1)
    f[1] = (sl.P - sv.P) / (R * T * rl)
    for i in 1:n
        f[i + 1] = log(rl / rv) + log(x[i] / y[i]) + sl.mu[i] - sv.mu[i]
    end
    all(isfinite, f) || return nothing
    return (f=f, y=y, rl=rl, rv=rv, sl=sl, sv=sv, el=el, ev=ev)
end

function bubble_newton(initial, T, x, par, liquid_context)
    u = copy(initial)
    for iteration in 1:100
        state = bubble_residual(u, T, x, par, liquid_context)
        state === nothing && return nothing
        err = maximum(abs, state.f)
        if err < 2e-10
            return (state=state, iterations=iteration)
        end
        n = length(u)
        jacobian = zeros(n, n)
        for k in 1:n
            h = 1e-5 * max(1.0, abs(u[k]))
            up, um = copy(u), copy(u)
            up[k] += h
            um[k] -= h
            sp = bubble_residual(up, T, x, par, liquid_context)
            sm = bubble_residual(um, T, x, par, liquid_context)
            if sp !== nothing && sm !== nothing
                jacobian[:, k] = (sp.f - sm.f) / (2 * h)
            elseif sp !== nothing
                jacobian[:, k] = (sp.f - state.f) / h
            elseif sm !== nothing
                jacobian[:, k] = (state.f - sm.f) / h
            else
                return nothing
            end
        end
        step = try
            jacobian \ state.f
        catch error
            if error isa SingularException || error isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        stepnorm = maximum(abs, step)
        stepnorm > 2.0 && (step = step * (2.0 / stepnorm))
        accepted = false
        alpha = 1.0
        for backtrack in 1:20
            trial = u - alpha * step
            candidate = bubble_residual(trial, T, x, par, liquid_context)
            if candidate !== nothing &&
               maximum(abs, candidate.f) < err * (1 - 1e-4 * alpha)
                u = trial
                accepted = true
                break
            end
            alpha /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function acceptable_bubble(result, T, x, par, liquid_context)
    result === nothing && return false
    s = result.state
    p = (s.sl.P + s.sv.P) / 2
    isfinite(p) && p > 0 || return false
    s.rl > 1.001 * s.rv || return false
    s.sl.Z > 0 && s.sv.Z > 0 || return false
    vc = context(T, s.y, par)
    pressure_eta(s.el, liquid_context).slope > 0 || return false
    pressure_eta(s.ev, vc).slope > 0 || return false
    max(abs(s.sl.P / p - 1), abs(s.sv.P / p - 1)) < 1e-7 || return false
    maximum(abs, s.f[2:end]) < 1e-8 || return false
    return true
end

# Corresponding-states estimates are used only to initialize the nonlinear
# solve. No estimate is substituted for the PC-SAFT equilibrium equations.
function bubble_initial_estimate(T, x, par)
    n = length(x)
    logps = zeros(n)
    for i in 1:n
        tc = 1.3 * par.epsilon[i] * sqrt(par.m[i])
        pc = 0.09 * R * tc /
             (NUMBER_PER_MOLAR * par.m[i] * par.sigma[i]^3)
        logps[i] = log(pc) + clamp(5.37 * (1 - tc / T), -60.0, 60.0)
    end
    weights = x .* exp.(clamp.(logps, -60.0, 60.0))
    p = clamp(sum(weights), 1e-3, 1e12)
    y = weights / sum(weights)
    if n == 2
        y1 = clamp(y[1], 1e-10, 1 - 1e-10)
        y = [y1, 1 - y1]
    end
    return p, y
end

function solve_bubble(T, x, par)
    lc = context(T, x, par)
    pguess, yguess = bubble_initial_estimate(T, x, par)
    n = length(x)
    wguess = n == 2 ? log(yguess[1] / yguess[2]) : 0.0
    shifts = n == 2 ? (0.0, 1.5, -1.5) : (0.0,)
    attempts = 0
    for shift in shifts
        w = clamp(wguess + shift, -22.0, 22.0)
        y = n == 2 ? [logistic(w), 1 - logistic(w)] : [1.0]
        vc = context(T, y, par)
        evguess = clamp(pguess / (R * T) * NUMBER_PER_MOLAR * vc.c3,
                        1e-6, 0.14)
        for el in (0.40, 0.30, 0.50, 0.20, 0.60)
            for factor in (1.0, 0.4, 2.0)
                ev = clamp(evguess * factor, 1e-8, 0.20)
                initial = n == 2 ? [log(el), log(ev), w] : [log(el), log(ev)]
                attempts += 1
                result = bubble_newton(initial, T, x, par, lc)
                if acceptable_bubble(result, T, x, par, lc)
                    return result, attempts
                end
            end
        end
    end
    return nothing, attempts
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute a binary isothermal bubble point by equating pressures and component
chemical potentials of distinct mechanically stable liquid and vapor phases.
Pure-component endpoints are treated as saturation calculations.
Failure to find a distinct coexistence solution returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, par = inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    masses(molar_mass_g_mol, length(x))
    active = findall(v -> v > 0, x)
    active_x = x[active]
    active_x = active_x / sum(active_x)
    active_par = (m=par.m[active], sigma=par.sigma[active],
                  epsilon=par.epsilon[active], kij=par.kij[active, active])
    result, attempts = solve_bubble(T, active_x, active_par)
    if result === nothing
        return (P_Pa=NaN, y_vapor=copy(x),
                rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                converged=false, attempts=attempts,
                reason="no distinct mechanically stable coexistence solution found")
    end
    s = result.state
    y = zeros(length(x))
    y[active] = s.y
    y /= sum(y)
    p = (s.sl.P + s.sv.P) / 2
    return (P_Pa=p, y_vapor=y, rho_liquid_mol_m3=s.rl,
            rho_vapor_mol_m3=s.rv, converged=true,
            iterations=result.iterations, attempts=attempts,
            pressure_residual_liquid=s.sl.P / p - 1,
            pressure_residual_vapor=s.sv.P / p - 1,
            log_fugacity_residual=s.f[2:end])
end

end