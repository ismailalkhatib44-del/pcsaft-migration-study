module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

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

# First derivatives in T, molar density, x1, x2, and the second
# derivative in molar density. Composition coordinates are independent.
struct Jet <: Number
    v::Float64
    g::NTuple{4,Float64}
    h::Float64
end

_j(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0), 0.0)
_var(v::Real, k::Int) =
    Jet(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, 4), 0.0)

function _unary(a::Jet, v::Float64, d1::Float64, d2::Float64)
    Jet(v, ntuple(i -> d1 * a.g[i], 4),
        d1 * a.h + d2 * a.g[2]^2)
end

Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], 4), a.h + b.h)
Base.:+(a::Jet, b::Real) = a + _j(b)
Base.:+(a::Real, b::Jet) = _j(a) + b
Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.g[i], 4), -a.h)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a - _j(b)
Base.:-(a::Real, b::Jet) = _j(a) - b

function Base.:*(a::Jet, b::Jet)
    Jet(a.v * b.v,
        ntuple(i -> a.g[i] * b.v + a.v * b.g[i], 4),
        a.h * b.v + 2.0 * a.g[2] * b.g[2] + a.v * b.h)
end

Base.:*(a::Jet, b::Real) = a * _j(b)
Base.:*(a::Real, b::Jet) = _j(a) * b

function Base.inv(a::Jet)
    w = inv(a.v)
    _unary(a, w, -w^2, 2.0 * w^3)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = _j(a) * inv(b)

function Base.:^(a::Jet, n::Integer)
    if n < 0
        return inv(a)^(-n)
    end
    result = _j(1.0)
    factor = a
    k = n
    while k > 0
        if isodd(k)
            result = result * factor
        end
        k = div(k, 2)
        if k > 0
            factor = factor * factor
        end
    end
    result
end

Base.exp(a::Jet) = begin
    v = exp(a.v)
    _unary(a, v, v, v)
end

Base.log(a::Jet) =
    _unary(a, log(a.v), inv(a.v), -inv(a.v)^2)
Base.log1p(a::Jet) =
    _unary(a, log1p(a.v), inv(1.0 + a.v), -inv(1.0 + a.v)^2)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _scalar(value, name; allow_zero=false)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$name must be finite"))
    good = allow_zero ? v >= 0.0 : v > 0.0
    good || throw(ArgumentError(
        allow_zero ? "$name must be nonnegative" : "$name must be positive"))
    v
end

function _vector(value, n, name; allow_zero=false)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    length(value) == n ||
        throw(ArgumentError("$name must have $n entries"))
    [_scalar(v, name; allow_zero=allow_zero) for v in value]
end

function _arguments(T, x, m, sigma, epsilon, kij; mass=nothing)
    temperature = _scalar(T, "temperature")
    x isa AbstractVector || throw(ArgumentError("composition must be a vector"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    composition = _vector(x, n, "composition"; allow_zero=true)
    total = sum(composition)
    total > 0.0 || throw(ArgumentError("composition must have positive sum"))
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    composition ./= total

    segments = _vector(m, n, "m")
    diameters = _vector(sigma, n, "sigma_A")
    energies = _vector(epsilon, n, "epsilon_K"; allow_zero=true)

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    interaction = Matrix{Float64}(kij)
    all(isfinite, interaction) ||
        throw(ArgumentError("kij must contain finite entries"))
    for i in 1:n
        abs(interaction[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        interaction[i, i] = 0.0
        for j in (i + 1):n
            scale = max(1.0, abs(interaction[i, j]), abs(interaction[j, i]))
            abs(interaction[i, j] - interaction[j, i]) <= 1.0e-12 * scale ||
                throw(ArgumentError("kij must be symmetric"))
            average = (interaction[i, j] + interaction[j, i]) / 2.0
            interaction[i, j] = average
            interaction[j, i] = average
        end
    end

    masses = mass === nothing ? Float64[] :
        _vector(mass, n, "molar_mass_g_mol")
    parameters = Parameters(segments, diameters, energies, interaction)
    temperature, composition, parameters, masses
end

function _packing_coefficient(T, x, p)
    moment = 0.0
    for i in eachindex(x)
        d = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        moment += x[i] * p.m[i] * d^3
    end
    (pi / 6.0) * NUMBER_DENSITY_FACTOR * moment
end

# Reduced residual Helmholtz energy a = Ares/(RT).
# All derivative calculations start from this expression.
function _kernel(T::Float64, rho::Float64, x::Vector{Float64}, p::Parameters)
    n = length(x)
    tt = _var(T, 1)
    rr = _var(rho, 2)
    xx = [_var(x[i], i + 2) for i in 1:n]
    d = [p.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / tt)) for i in 1:n]
    number_density = NUMBER_DENSITY_FACTOR * rr

    moments = [_j(0.0) for _ in 1:4]
    for i in 1:n
        weight = xx[i] * p.m[i]
        moments[1] = moments[1] + weight
        moments[2] = moments[2] + weight * d[i]
        moments[3] = moments[3] + weight * d[i]^2
        moments[4] = moments[4] + weight * d[i]^3
    end
    mbar, M1, M2, M3 = moments
    eta = (pi / 6.0) * number_density * M3
    zeta2 = (pi / 6.0) * number_density * M2
    om = 1.0 - eta

    # Algebraic form of A.6 without density divisions. It is regular at rho=0.
    shapeA = M1 * M2 / (mbar * M3)
    shapeB = M2^3 / (mbar * M3^2)
    ahs = 3.0 * shapeA * eta / om +
          shapeB * eta / om^2 +
          (shapeB - 1.0) * log1p(-eta)

    ahc = mbar * ahs
    for i in 1:n
        contact_length = d[i] / 2.0
        gii = 1.0 / om +
              3.0 * contact_length * zeta2 / om^2 +
              2.0 * contact_length^2 * zeta2^2 / om^3
        ahc = ahc - xx[i] * (p.m[i] - 1.0) * log(gii)
    end

    t1 = (mbar - 1.0) / mbar
    t2 = t1 * (mbar - 2.0) / mbar
    I1 = _j(0.0)
    I2 = _j(0.0)
    for j in 7:-1:1
        ai = A0[j] + t1 * A1[j] + t2 * A2[j]
        bi = B0[j] + t1 * B1[j] + t2 * B2[j]
        I1 = I1 * eta + ai
        I2 = I2 * eta + bi
    end

    f1 = (8.0 * eta - 2.0 * eta^2) / om^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (om * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)

    S1 = _j(0.0)
    S2 = _j(0.0)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / tt
        weight = xx[i] * xx[j] * p.m[i] * p.m[j] * sij^3
        S1 = S1 + weight * eij
        S2 = S2 + weight * eij^2
    end
    adisp = -2.0 * pi * number_density * I1 * S1 -
            pi * number_density * mbar * C1 * I2 * S2
    a = ahc + adisp

    Z = 1.0 + rho * a.g[2]
    pressure = rho * R * T * Z
    dPdrho = R * T * (1.0 + 2.0 * rho * a.g[2] + rho^2 * a.h)
    (a=a.v, aT=a.g[1], arho=a.g[2],
     ax=[a.g[i + 2] for i in 1:n],
     eta=eta.v, Z=Z, P=pressure, dPdrho=dPdrho)
end

_finite(q) = isfinite(q.a) && isfinite(q.aT) && isfinite(q.arho) &&
             isfinite(q.eta) && isfinite(q.Z) && isfinite(q.P) &&
             isfinite(q.dPdrho) && all(isfinite, q.ax)

function _lnphi(q, x)
    common = q.a + q.Z - 1.0 - log(q.Z)
    weighted = sum(x .* q.ax)
    [common + q.ax[i] - weighted for i in eachindex(x)]
end

function _bisect(f, lo, hi; ftol=0.0, maxiter=220)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) || return NaN
    abs(flo) <= ftol && return lo
    abs(fhi) <= ftol && return hi
    signbit(flo) != signbit(fhi) || return NaN
    best = abs(flo) < abs(fhi) ? lo : hi
    besterror = min(abs(flo), abs(fhi))
    for _ in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        (mid == lo || mid == hi) && return best
        fm = f(mid)
        isfinite(fm) || return NaN
        if abs(fm) < besterror
            best, besterror = mid, abs(fm)
        end
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    best
end

function _deduplicate(values; relative=1.0e-10, floor=1.0e-12)
    result = Float64[]
    for v in sort(values)
        isfinite(v) || continue
        if isempty(result) ||
           abs(v - result[end]) > relative * max(abs(v), abs(result[end]), floor)
            push!(result, v)
        end
    end
    result
end

# Cache an isotherm at fixed composition. Stationary points augment the
# pressure scan so roots close to spinodals can be bracketed.
function _isotherm(T, x, p)
    packing = _packing_coefficient(T, x, p)
    isfinite(packing) && packing > 0.0 || return nothing
    grid = sort(unique(vcat(
        [0.0],
        collect(10.0 .^ range(-14.0, -3.0; length=72)),
        collect(range(0.001, ETA_MAX; length=561)))))
    samples = NamedTuple[]
    derivatives = Float64[]
    for eta in grid
        q = _kernel(T, eta / packing, x, p)
        push!(samples, (eta=eta, P=q.P))
        push!(derivatives, q.dPdrho / (R * T))
    end
    stationary = Float64[]
    derivative(eta) = _kernel(T, eta / packing, x, p).dPdrho / (R * T)
    for i in 1:(length(grid) - 1)
        a, b = derivatives[i], derivatives[i + 1]
        if !(isfinite(a) && isfinite(b))
            continue
        end
        if a == 0.0 && grid[i] > 0.0
            push!(stationary, grid[i])
        end
        if signbit(a) != signbit(b)
            root = _bisect(derivative, grid[i], grid[i + 1]; ftol=1.0e-12)
            if isfinite(root) && 0.0 < root < ETA_MAX
                push!(stationary, root)
            end
        end
    end
    stationary = _deduplicate(stationary; relative=1.0e-11)
    for eta in stationary
        push!(samples, (eta=eta, P=_kernel(T, eta / packing, x, p).P))
    end
    sort!(samples; by=s -> s.eta)
    edges = vcat([0.0], stationary, [ETA_MAX])
    edgepressures = [_kernel(T, eta / packing, x, p).P for eta in edges]
    (T=T, x=x, p=p, packing=packing, samples=samples,
     edges=edges, edgepressures=edgepressures)
end

function _density_roots(iso, pressure)
    iso === nothing && return NamedTuple[]
    ptol = max(1.0e-9 * pressure,
               32.0 * eps(Float64) * max(pressure, 1.0))
    ftol = min(ptol, 0.001 * pressure)
    candidates = Float64[]
    residual(eta) =
        _kernel(iso.T, eta / iso.packing, iso.x, iso.p).P - pressure
    samples = iso.samples
    for i in 1:(length(samples) - 1)
        left, right = samples[i], samples[i + 1]
        fa, fb = left.P - pressure, right.P - pressure
        isfinite(fa) && isfinite(fb) || continue
        abs(fa) <= ftol && push!(candidates, left.eta)
        abs(fb) <= ftol && push!(candidates, right.eta)
        if signbit(fa) != signbit(fb)
            root = _bisect(residual, left.eta, right.eta; ftol=ftol)
            isfinite(root) && push!(candidates, root)
        end
    end
    candidates = _deduplicate(candidates; relative=1.0e-9)
    roots = NamedTuple[]
    for eta in candidates
        0.0 < eta < ETA_MAX || continue
        rho = eta / iso.packing
        q = _kernel(iso.T, rho, iso.x, iso.p)
        if _finite(q) && q.Z > 0.0 && q.dPdrho > 0.0 &&
           abs(q.P - pressure) <= 10.0 * ptol
            push!(roots, (rho=rho, eta=eta, q=q))
        end
    end
    sort!(roots; by=root -> root.rho)
    roots
end

function _state_failure(n, reason)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, P_Pa=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_P_J_mol_K=NaN, Gres_J_mol=NaN, lnphi=fill(NaN, n),
     converged=false, reason=reason)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT pressure at a fixed molar density.
A zero density returns the ideal-gas limit. Negative EOS pressures can
occur on homogeneous isotherms and are returned as calculated.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, parameters, _ =
        _arguments(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _scalar(rho_mol_m3, "molar density"; allow_zero=true)
    eta = rho * _packing_coefficient(T, composition, parameters)
    isfinite(eta) && eta < ETA_MAX ||
        throw(DomainError(rho, "density exceeds the supported packing interval"))
    q = _kernel(T, rho, composition, parameters)
    (P_Pa=q.P, Z=q.Z, Ares_J_mol=R * T * q.a,
     converged=_finite(q), eta=q.eta, dP_drho=q.dPdrho)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return a homogeneous state. Phase is "stable", "vapor", or "liquid".
Sres_J_mol_K uses the fixed-volume residual convention in the supplied
public table. Sres_P_J_mol_K adds R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, parameters, masses =
        _arguments(T_K, x, m, sigma_A, epsilon_K, kij;
                   mass=molar_mass_g_mol)
    pressure = _scalar(P_Pa, "pressure")
    phase isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    requested_phase = lowercase(String(phase))
    requested_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    iso = _isotherm(T, composition, parameters)
    roots = _density_roots(iso, pressure)
    isempty(roots) &&
        return _state_failure(length(composition),
                              "No mechanically stable pressure root converged.")
    selected = if requested_phase == "vapor"
        roots[1]
    elseif requested_phase == "liquid"
        roots[end]
    else
        gibbs = [root.q.a + root.q.Z - 1.0 - log(root.q.Z) for root in roots]
        roots[argmin(gibbs)]
    end
    q, rho = selected.q, selected.rho
    entropy_v = -R * (q.a + T * q.aT)
    entropy_p = entropy_v + R * log(q.Z)
    lnphi = _lnphi(q, composition)
    if !all(isfinite, lnphi)
        return _state_failure(length(composition), "Fugacity evaluation failed.")
    end
    (rho_mol_m3=rho,
     rho_mass_kg_m3=rho * sum(composition .* masses) / 1000.0,
     P_Pa=q.P, Z=q.Z,
     Ares_J_mol=R * T * q.a,
     Hres_J_mol=R * T * (-T * q.aT + q.Z - 1.0),
     Sres_J_mol_K=entropy_v,
     Sres_P_J_mol_K=entropy_p,
     Gres_J_mol=R * T * (q.a + q.Z - 1.0 - log(q.Z)),
     lnphi=lnphi, eta=q.eta, converged=true, reason="")
end

function _bubble_failure(n, reason)
    (P_Pa=NaN, y_vapor=fill(NaN, n),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, reason=reason)
end

function _saturation_data(iso, pressure, active)
    roots = _density_roots(iso, pressure)
    length(roots) >= 2 || return nothing
    liquid, vapor = roots[end], roots[1]
    liquid.eta > vapor.eta * (1.0 + 1.0e-6) || return nothing
    lpL, lpV = _lnphi(liquid.q, iso.x), _lnphi(vapor.q, iso.x)
    difference = lpL[active] - lpV[active]
    isfinite(difference) || return nothing
    (P=pressure, liquid=liquid, vapor=vapor, difference=difference)
end

# Pure-component coexistence uses pressure roots and equal fugacities.
function _saturation(T, x, p)
    iso = _isotherm(T, x, p)
    iso === nothing && return nothing
    length(iso.edges) >= 4 || return nothing
    active = argmax(x)
    high = iso.edgepressures[2]
    lowspin = iso.edgepressures[3]
    isfinite(high) && isfinite(lowspin) || return nothing
    high > 0.0 && lowspin < high || return nothing
    if lowspin > 0.0
        margin = 1.0e-7 * (high - lowspin)
        low, high = lowspin + margin, high - margin
    else
        low = max(high * 1.0e-18, 1.0e-14)
        high *= 1.0 - 1.0e-7
    end
    0.0 < low < high || return nothing
    previous = nothing
    for logp in range(log(low), log(high); length=100)
        data = _saturation_data(iso, exp(logp), active)
        if data === nothing
            previous = nothing
            continue
        end
        abs(data.difference) <= 1.0e-9 && return data
        if previous !== nothing &&
           signbit(previous.data.difference) != signbit(data.difference)
            function f(z)
                trial = _saturation_data(iso, exp(z), active)
                trial === nothing ? NaN : trial.difference
            end
            solution = _bisect(f, previous.logp, logp; ftol=1.0e-10)
            if isfinite(solution)
                answer = _saturation_data(iso, exp(solution), active)
                if answer !== nothing && abs(answer.difference) <= 1.0e-7
                    return answer
                end
            end
        end
        previous = (logp=logp, data=data)
    end
    nothing
end

# Both fractions are calculated separately to retain very small components.
function _binary_composition(z)
    if z >= 0.0
        w = exp(-z)
        [1.0 / (1.0 + w), w / (1.0 + w)]
    else
        w = exp(z)
        [w / (1.0 + w), 1.0 / (1.0 + w)]
    end
end

function _bubble_residual(u, T, x, p, packingL)
    all(isfinite, u) || return nothing
    pressure, rhoL, rhoV = exp(u[1]), exp(u[2]), exp(u[3])
    isfinite(pressure) && isfinite(rhoL) && isfinite(rhoV) || return nothing
    pressure > 0.0 && rhoL > 0.0 && rhoV > 0.0 || return nothing
    y = _binary_composition(u[4])
    all(v -> isfinite(v) && v > 0.0, y) || return nothing
    etaL = packingL * rhoL
    etaV = _packing_coefficient(T, y, p) * rhoV
    0.0 < etaV < etaL < ETA_MAX || return nothing
    etaL > etaV * (1.0 + 1.0e-7) || return nothing
    qL = _kernel(T, rhoL, x, p)
    qV = _kernel(T, rhoV, y, p)
    _finite(qL) && _finite(qV) || return nothing
    qL.P > 0.0 && qV.P > 0.0 && qL.Z > 0.0 && qV.Z > 0.0 ||
        return nothing
    lpL, lpV = _lnphi(qL, x), _lnphi(qV, y)
    residual = [
        log(qL.P) - u[1],
        log(qV.P) - u[1],
        log(x[1]) + lpL[1] - log(y[1]) - lpV[1],
        log(x[2]) + lpL[2] - log(y[2]) - lpV[2]
    ]
    all(isfinite, residual) || return nothing
    (P=pressure, y=y, rhoL=rhoL, rhoV=rhoV, r=residual, qL=qL, qV=qV)
end

_maxabs(v) = maximum(abs.(v))

function _bubble_newton(initial, T, x, p, packingL)
    u = copy(initial)
    for _ in 1:80
        data = _bubble_residual(u, T, x, p, packingL)
        data === nothing && return nothing
        error = _maxabs(data.r)
        error < 5.0e-9 && return data
        J = zeros(4, 4)
        h = 1.0e-5
        for j in 1:4
            plus, minus = copy(u), copy(u)
            plus[j] += h
            minus[j] -= h
            fp = _bubble_residual(plus, T, x, p, packingL)
            fm = _bubble_residual(minus, T, x, p, packingL)
            if fp !== nothing && fm !== nothing
                J[:, j] = (fp.r - fm.r) / (2.0 * h)
            elseif fp !== nothing
                J[:, j] = (fp.r - data.r) / h
            elseif fm !== nothing
                J[:, j] = (data.r - fm.r) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3)
            step = try
                if damping == 0.0
                    -(J \ data.r)
                else
                    -((J' * J + damping * I) \ (J' * data.r))
                end
            catch
                nothing
            end
            step === nothing && continue
            all(isfinite, step) || continue
            step ./= max(1.0, _maxabs(step) / 2.0)
            alpha = 1.0
            for _ in 1:18
                candidate = u + alpha * step
                trial = _bubble_residual(candidate, T, x, p, packingL)
                if trial !== nothing &&
                   _maxabs(trial.r) < error * (1.0 - 1.0e-4 * alpha)
                    u = candidate
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    data = _bubble_residual(u, T, x, p, packingL)
    data !== nothing && _maxabs(data.r) < 5.0e-8 ? data : nothing
end

# Re-solve both pressure branches before accepting a Newton candidate.
function _finish_bubble(data, liquid_iso, T, x, p)
    liquid_roots = _density_roots(liquid_iso, data.P)
    vapor_iso = _isotherm(T, data.y, p)
    vapor_roots = _density_roots(vapor_iso, data.P)
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    liquid, vapor = liquid_roots[end], vapor_roots[1]
    liquid.eta > vapor.eta * (1.0 + 1.0e-6) || return nothing
    lpL, lpV = _lnphi(liquid.q, x), _lnphi(vapor.q, data.y)
    errors = [log(x[i]) + lpL[i] - log(data.y[i]) - lpV[i] for i in 1:2]
    all(isfinite, errors) && _maxabs(errors) < 2.0e-7 || return nothing
    y = data.y / sum(data.y)
    (P_Pa=data.P, y_vapor=y,
     rho_liquid_mol_m3=liquid.rho, rho_vapor_mol_m3=vapor.rho,
     lnphi_liquid=lpL, lnphi_vapor=lpV,
     equilibrium_residual=_maxabs(errors), converged=true, reason="")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point. Endpoint liquid compositions
reduce to pure-fluid saturation. A one-component input is also supported.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p, _ = _arguments(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                            mass=molar_mass_g_mol)
    n = length(x)
    if n == 1 || count(v -> v > 0.0, x) == 1
        sat = _saturation(T, x, p)
        sat === nothing &&
            return _bubble_failure(n, "Pure-fluid saturation did not converge.")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.liquid.rho,
                rho_vapor_mol_m3=sat.vapor.rho,
                lnphi_liquid=_lnphi(sat.liquid.q, x),
                lnphi_vapor=_lnphi(sat.vapor.q, x),
                equilibrium_residual=abs(sat.difference),
                converged=true, reason="")
    end

    liquid_iso = _isotherm(T, x, p)
    liquid_iso === nothing &&
        return _bubble_failure(n, "Invalid numerical packing coefficient.")
    packingL = liquid_iso.packing

    weights = zeros(2)
    for i in 1:2
        pure = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
        sat = _saturation(T, [1.0], pure)
        if sat === nothing
            packing = _packing_coefficient(T, [1.0], pure)
            weights[i] = 0.05 * R * T / packing
        else
            weights[i] = sat.P
        end
    end
    basepressure = sum(x .* weights)
    isfinite(basepressure) && basepressure > 0.0 ||
        return _bubble_failure(n, "Bubble starting estimates were not finite.")

    guessed_logit = log(x[1]) + log(weights[1]) -
                    log(x[2]) - log(weights[2])
    liquid_logit = log(x[1]) - log(x[2])
    logits = unique([guessed_logit, liquid_logit, 0.0,
                     log(9.0), -log(9.0), log(99.0), -log(99.0)])
    vapor_starts = NamedTuple[]
    for z in logits
        y = _binary_composition(z)
        all(v -> v > 0.0 && isfinite(v), y) || continue
        packingV = _packing_coefficient(T, y, p)
        isfinite(packingV) && packingV > 0.0 || continue
        push!(vapor_starts,
              (z=z, y=y, packing=packingV, iso=_isotherm(T, y, p)))
    end

    for factor in (1.0, 0.4, 2.0, 0.1, 5.0)
        pressure = basepressure * factor
        isfinite(pressure) && pressure > 0.0 || continue
        liquid_roots = _density_roots(liquid_iso, pressure)
        liquid_densities = Float64[]
        if !isempty(liquid_roots)
            push!(liquid_densities, liquid_roots[end].rho)
        end
        append!(liquid_densities, [0.50 / packingL, 0.62 / packingL,
                                  0.68 / packingL])
        for start in vapor_starts
            vapor_roots = _density_roots(start.iso, pressure)
            dilute = min(pressure / (R * T), 0.015 / start.packing)
            vapor_densities = [dilute]
            if !isempty(vapor_roots)
                pushfirst!(vapor_densities, vapor_roots[1].rho)
            end
            for rhoL in liquid_densities, rhoV in unique(vapor_densities)
                initial = [log(pressure), log(rhoL), log(rhoV), start.z]
                data = _bubble_newton(initial, T, x, p, packingL)
                data === nothing && continue
                answer = _finish_bubble(data, liquid_iso, T, x, p)
                answer !== nothing && return answer
            end
        end
    end
    _bubble_failure(n, "No distinct mechanically stable bubble solution converged.")
end

end