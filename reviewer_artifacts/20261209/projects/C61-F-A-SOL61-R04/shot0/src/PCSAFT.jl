module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1e-8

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

# A small, private forward-mode derivative type. The independent variables
# are SI molar density, temperature, and the two unconstrained mole fractions.
struct Jet
    v::Float64
    d::NTuple{4,Float64}
end

Jet(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0))
seed(v, k) = Jet(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, 4))

Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4))
Base.:+(a::Jet, b::Real) = Jet(a.v + Float64(b), a.d)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.d[i], 4))
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::Jet) = Jet(a) - b
Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4))
Base.:*(a::Jet, b::Real) =
    Jet(a.v * Float64(b), ntuple(i -> a.d[i] * Float64(b), 4))
Base.:*(a::Real, b::Jet) = b * a
Base.:/(a::Jet, b::Jet) =
    Jet(a.v / b.v, ntuple(i -> (a.d[i] - (a.v / b.v) * b.d[i]) / b.v, 4))
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = Jet(a) / b
Base.inv(a::Jet) = 1.0 / a

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    v = a.v^n
    factor = n * a.v^(n - 1)
    return Jet(v, ntuple(i -> factor * a.d[i], 4))
end

Base.exp(a::Jet) = begin
    v = exp(a.v)
    Jet(v, ntuple(i -> v * a.d[i], 4))
end
Base.log(a::Jet) = Jet(log(a.v), ntuple(i -> a.d[i] / a.v, 4))
Base.log1p(a::Jet) =
    Jet(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), 4))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive_scalar(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(DomainError(value, "$label must be finite and positive"))
    return v
end

function _positive_vector(values, n, label)
    values isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    length(values) == n ||
        throw(DimensionMismatch("$label must have $n entries"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$label entries must be real"))
    result = Float64.(values)
    all(v -> isfinite(v) && v > 0.0, result) ||
        throw(DomainError(values, "$label entries must be finite and positive"))
    return result
end

function _composition(values)
    values isa AbstractVector ||
        throw(ArgumentError("composition must be a vector"))
    n = length(values)
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are supported"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("composition entries must be real"))
    x = Float64.(values)
    all(v -> isfinite(v) && v >= 0.0, x) ||
        throw(DomainError(values, "composition must be finite and nonnegative"))
    total = sum(x)
    total > 0.0 && isapprox(total, 1.0; atol=1e-10, rtol=1e-8) ||
        throw(DomainError(values, "composition must sum to one"))
    return x ./ total
end

function _parameters(n, m, sigma, epsilon, kij)
    mm = _positive_vector(m, n, "m")
    ss = _positive_vector(sigma, n, "sigma_A")
    ee = _positive_vector(epsilon, n, "epsilon_K")
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij entries must be real"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(DomainError(kij, "kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(DomainError(kij, "kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(DomainError(kij, "kij must be symmetric"))
            average = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = average
            kk[j, i] = average
        end
    end
    return Parameters(mm, ss, ee, kk)
end

function _density_coefficient(T, x, p)
    moment = 0.0
    for i in eachindex(x)
        d = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        moment += x[i] * p.m[i] * d^3
    end
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR * moment
end

# Gross and Sadowski (2001), A.4-A.19. This function deliberately does
# not normalize its internal x variables: composition partial derivatives
# are unconstrained, as required when forming chemical potentials.
function _helmholtz(Tvalue, rhovalue, xvalue, p)
    n = length(xvalue)
    T = seed(Tvalue, 2)
    rho = seed(rhovalue, 1)
    x = [seed(xvalue[i], i + 2) for i in 1:n]
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]

    moments = [Jet(0.0) for _ in 1:4]
    for i in 1:n
        for k in 0:3
            moments[k + 1] = moments[k + 1] + x[i] * p.m[i] * d[i]^k
        end
    end

    mbar = moments[1]
    rho_number = rho * NUMBER_DENSITY_FACTOR
    factor = (pi / 6.0) * rho_number
    zeta2 = factor * moments[3]
    eta = factor * moments[4]
    q = 1.0 - eta

    # Algebraic reformulation of A.6 eliminates divisions by density.
    # It remains regular at rho=0 and at very dilute states.
    ratio12 = moments[2] * moments[3] / (moments[1] * moments[4])
    ratio23 = moments[3]^3 / (moments[1] * moments[4]^2)
    ahs = 3.0 * eta * ratio12 / q +
          eta * ratio23 / q^2 +
          (ratio23 - 1.0) * log1p(-eta)

    ahc = mbar * ahs
    for i in 1:n
        contact = d[i] / 2.0
        g = 1.0 / q +
            3.0 * contact * zeta2 / q^2 +
            2.0 * contact^2 * zeta2^2 / q^3
        ahc = ahc - x[i] * (p.m[i] - 1.0) * log(g)
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    I1 = Jet(0.0)
    I2 = Jet(0.0)
    power = Jet(1.0)
    for k in 1:7
        ai = A0[k] + chain1 * A1[k] + chain2 * A2[k]
        bi = B0[k] + chain1 * B1[k] + chain2 * B2[k]
        I1 = I1 + ai * power
        I2 = I2 + bi * power
        power = power * eta
    end

    compression = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q * (2.0 - eta))^2
    C1 = 1.0 / compression

    S1 = Jet(0.0)
    S2 = Jet(0.0)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        S1 = S1 + weight * eij
        S2 = S2 + weight * eij^2
    end

    adisp = -2.0 * pi * rho_number * I1 * S1 -
             pi * rho_number * mbar * C1 * I2 * S2
    return ahc + adisp
end

function _thermo(T, rho, x, p)
    a = _helmholtz(T, rho, x, p)
    Z = 1.0 + rho * a.d[1]
    pressure = rho * R * T * Z
    dx = [a.d[i + 2] for i in eachindex(x)]
    correction = dot(x, dx)
    mu = [a.v + Z - 1.0 + dx[i] - correction for i in eachindex(x)]
    lnphi = Z > 0.0 ? mu .- log(Z) : fill(NaN, length(x))
    return (a=a.v, aT=a.d[2], Z=Z, P=pressure, mu=mu, lnphi=lnphi)
end

function _pressure_eta(T, eta, x, p, coefficient)
    return _thermo(T, eta / coefficient, x, p).P
end

const ETA_GRID = sort(unique(vcat(
    [0.0],
    [10.0^v for v in range(-13.0, log10(ETA_MAX); length=110)],
    collect(range(ETA_MAX / 1024.0, ETA_MAX; length=1024))
)))

function _curve(T, x, p)
    coefficient = _density_coefficient(T, x, p)
    values = [_pressure_eta(T, eta, x, p, coefficient) for eta in ETA_GRID]
    return (coefficient=coefficient, values=values)
end

function _bisect_eta(T, target, x, p, coefficient, left, right)
    fl = _pressure_eta(T, left, x, p, coefficient) - target
    for _ in 1:85
        middle = (left + right) / 2.0
        fm = _pressure_eta(T, middle, x, p, coefficient) - target
        if abs(fm) <= 2e-11 * max(target, 1.0) ||
           right - left <= 8.0 * eps(Float64) * max(abs(middle), 1e-3)
            return middle
        end
        if signbit(fl) == signbit(fm)
            left = middle
            fl = fm
        else
            right = middle
        end
    end
    return (left + right) / 2.0
end

function _mechanically_stable(T, rho, x, p)
    coefficient = _density_coefficient(T, x, p)
    eta = coefficient * rho
    h = max(eta * 1e-6, 1e-10)
    left = max(0.0, eta - h)
    right = min(ETA_MAX, eta + h)
    right > left || return false
    pl = _pressure_eta(T, left, x, p, coefficient)
    pr = _pressure_eta(T, right, x, p, coefficient)
    return isfinite(pl) && isfinite(pr) && pr > pl
end

function _roots_at(T, target, x, p, curve)
    etas = Float64[]
    vals = curve.values
    coefficient = curve.coefficient
    for k in 2:length(ETA_GRID)
        left, right = ETA_GRID[k - 1], ETA_GRID[k]
        fl, fr = vals[k - 1] - target, vals[k] - target
        isfinite(fl) && isfinite(fr) || continue
        if fl == 0.0
            push!(etas, left)
        elseif fr == 0.0
            push!(etas, right)
        elseif signbit(fl) != signbit(fr)
            push!(etas, _bisect_eta(T, target, x, p, coefficient, left, right))
        end
    end
    sort!(etas)
    roots = NamedTuple[]
    previous = -1.0
    for eta in etas
        eta > 0.0 || continue
        abs(eta - previous) <= 1e-10 * max(eta, 1e-4) && continue
        previous = eta
        rho = eta / coefficient
        _mechanically_stable(T, rho, x, p) || continue
        t = _thermo(T, rho, x, p)
        if isfinite(t.a) && isfinite(t.P) && isfinite(t.Z) && t.Z > 0.0 &&
           abs(t.P - target) <= 1e-7 * max(target, 1.0)
            push!(roots, (rho=rho, eta=eta, thermo=t))
        end
    end
    return roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed SI molar density. Zero density is
allowed and returns the ideal-gas limit. Densities at or above the segment
close-packing bound are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    xx = _composition(x)
    p = _parameters(length(xx), m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(DomainError(rho_mol_m3, "density must be finite and nonnegative"))
    eta = rho * _density_coefficient(T, xx, p)
    eta < ETA_MAX ||
        throw(DomainError(rho, "density exceeds the segment packing limit"))
    t = _thermo(T, rho, xx, p)
    finite = isfinite(t.P) && isfinite(t.Z) && isfinite(t.a)
    return (P_Pa=t.P, Z=t.Z, Ares_J_mol=R * T * t.a,
            eta=eta, converged=finite)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
            phi=fill(NaN, n), lnphi=fill(NaN, n),
            P_calculated_Pa=NaN, pressure_residual=Inf,
            converged=false, message=message)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable density root. "vapor" selects the least dense
root, "liquid" the most dense, and "stable" the root of lowest molar Gibbs
energy at the supplied composition.

Sres_J_mol_K is the residual entropy relative to the ideal gas at the same
T and density, matching the supplied public table. Sres_PT_J_mol_K additionally
provides the residual entropy at the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_scalar(T_K, "T_K")
    pressure = _positive_scalar(P_Pa, "P_Pa")
    xx = _composition(x)
    n = length(xx)
    p = _parameters(n, m, sigma_A, epsilon_K, kij)
    mw = _positive_vector(molar_mass_g_mol, n, "molar_mass_g_mol")
    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots_at(T, pressure, xx, p, _curve(T, xx, p))
    isempty(roots) && return _failed_state(n, "No resolved mechanically stable density root")
    index = if phase_name == "vapor"
        1
    elseif phase_name == "liquid"
        length(roots)
    else
        energies = [v.thermo.a + v.thermo.Z - 1.0 - log(v.thermo.Z)
                    for v in roots]
        argmin(energies)
    end
    root = roots[index]
    t = root.thermo
    A = R * T * t.a
    H = R * T * (-T * t.aT + t.Z - 1.0)
    S = -R * (t.a + T * t.aT)
    Spt = S + R * log(t.Z)
    G = R * T * (t.a + t.Z - 1.0 - log(t.Z))
    phi = exp.(t.lnphi)
    residual = abs(t.P - pressure) / pressure
    success = all(isfinite, (A, H, S, Spt, G)) &&
              all(isfinite, phi) && residual <= 1e-7
    return (rho_mol_m3=root.rho,
            rho_mass_kg_m3=root.rho * dot(xx, mw) * 1e-3,
            Z=t.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_PT_J_mol_K=Spt,
            Gres_J_mol=G, phi=phi, lnphi=t.lnphi,
            P_calculated_Pa=t.P, pressure_residual=residual,
            eta=root.eta, density_root_count=length(roots),
            converged=success,
            message=success ? "Converged" : "Nonfinite properties or pressure residual")
end

# Pure-fluid saturation supplies generic physical seeds for continuation.
# It is computed from the EOS, not from a compound database or reference row.
function _saturation_difference(T, pressure, x, p, curve)
    roots = _roots_at(T, pressure, x, p, curve)
    length(roots) >= 2 || return nothing
    liquid, vapor = roots[end], roots[1]
    liquid.rho > vapor.rho * 1.00001 || return nothing
    tl, tv = liquid.thermo, vapor.thermo
    gl = tl.a + tl.Z - 1.0 - log(tl.Z)
    gv = tv.a + tv.Z - 1.0 - log(tv.Z)
    return (difference=gl - gv, P=pressure,
            rhol=liquid.rho, rhov=vapor.rho)
end

function _pure_saturation(T, x, p)
    curve = _curve(T, x, p)
    values = curve.values
    peaks = Float64[]
    for i in 2:(length(values) - 1)
        if values[i] > values[i - 1] && values[i] >= values[i + 1] &&
           values[i] > 0.0 && isfinite(values[i])
            push!(peaks, values[i])
        end
    end
    isempty(peaks) && return nothing
    upper = maximum(peaks)
    pressures = sort(unique(vcat(
        [upper * 10.0^z for z in range(-8.0, -0.00001; length=90)],
        [upper * f for f in range(0.02, 0.99999; length=55)]
    )))
    previous = nothing
    for pressure in pressures
        current = _saturation_difference(T, pressure, x, p, curve)
        current === nothing && continue
        abs(current.difference) < 1e-10 && return current
        if previous !== nothing &&
           signbit(previous.difference) != signbit(current.difference)
            lo, hi = log(previous.P), log(current.P)
            flo = previous.difference
            best = current
            for _ in 1:65
                middle = (lo + hi) / 2.0
                trial = _saturation_difference(T, exp(middle), x, p, curve)
                trial === nothing && return nothing
                best = trial
                if abs(trial.difference) < 1e-10 || hi - lo < 2e-11
                    return trial
                end
                if signbit(trial.difference) == signbit(flo)
                    lo = middle
                    flo = trial.difference
                else
                    hi = middle
                end
            end
            return best
        end
        previous = current
    end
    return nothing
end

_logistic(v) = v >= 0.0 ? 1.0 / (1.0 + exp(-v)) : exp(v) / (1.0 + exp(v))
_logit(v) = log(v) - log1p(-v)

function _bubble_seed(T, x, y, rhol, rhov, p)
    el = clamp(rhol * _density_coefficient(T, x, p) / ETA_MAX, 1e-10, 0.98)
    ev = clamp(rhov * _density_coefficient(T, y, p) / ETA_MAX, 1e-12, 0.95)
    yy = clamp(y[1], 1e-12, 1.0 - 1e-12)
    return [_logit(el), _logit(ev), _logit(yy)]
end

# Pressure equality and equality of total chemical potentials.
# Using log(rho*x) + mu_res avoids taking logs of trial pressures.
function _bubble_trial(u, T, x, p)
    all(isfinite, u) && maximum(abs.(u)) < 35.0 || return nothing
    etal = ETA_MAX * _logistic(u[1])
    etav = ETA_MAX * _logistic(u[2])
    y1 = _logistic(u[3])
    y = [y1, 1.0 - y1]
    rhol = etal / _density_coefficient(T, x, p)
    rhov = etav / _density_coefficient(T, y, p)
    rhol > rhov * 1.000001 || return nothing
    tl = _thermo(T, rhol, x, p)
    tv = _thermo(T, rhov, y, p)
    common = log(rhol / rhov)
    residual = [
        10.0 * (tl.P - tv.P) / (R * T * (rhol + rhov)),
        common + log(x[1] / y[1]) + tl.mu[1] - tv.mu[1],
        common + log(x[2] / y[2]) + tl.mu[2] - tv.mu[2]
    ]
    all(isfinite, residual) || return nothing
    return (residual=residual, P=(tl.P + tv.P) / 2.0,
            Pl=tl.P, Pv=tv.P, rhol=rhol, rhov=rhov,
            y=y, x=copy(x), u=copy(u), tl=tl, tv=tv)
end

function _valid_bubble(trial, T, x, p)
    trial.P > 0.0 && isfinite(trial.P) || return false
    trial.rhol > trial.rhov * 1.00001 || return false
    abs(trial.Pl - trial.Pv) <= 1e-6 * max(trial.P, 1.0) || return false
    maximum(abs.(trial.residual[2:3])) <= 1e-7 || return false
    _mechanically_stable(T, trial.rhol, x, p) || return false
    _mechanically_stable(T, trial.rhov, trial.y, p) || return false
    return true
end

function _solve_bubble(T, x, p, initial)
    u = copy(initial)
    trial = _bubble_trial(u, T, x, p)
    trial === nothing && return nothing
    identity3 = Matrix{Float64}(I, 3, 3)
    for _ in 1:100
        residual = trial.residual
        if maximum(abs.(residual)) < 3e-10
            return _valid_bubble(trial, T, x, p) ? trial : nothing
        end
        J = zeros(3, 3)
        for j in 1:3
            h = 2e-5
            plus = copy(u)
            minus = copy(u)
            plus[j] += h
            minus[j] -= h
            tp = _bubble_trial(plus, T, x, p)
            tm = _bubble_trial(minus, T, x, p)
            if tp !== nothing && tm !== nothing
                J[:, j] = (tp.residual - tm.residual) / (2.0 * h)
            elseif tp !== nothing
                J[:, j] = (tp.residual - residual) / h
            elseif tm !== nothing
                J[:, j] = (residual - tm.residual) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        directions = Vector{Float64}[]
        try
            direction = J \ residual
            all(isfinite, direction) && push!(directions, direction)
        catch
            # Damped least-squares directions below handle singular Jacobians.
        end
        JTJ = transpose(J) * J
        JTr = transpose(J) * residual
        for damping in (1e-7, 1e-5, 1e-3, 0.1, 10.0)
            try
                direction = (JTJ + damping * identity3) \ JTr
                all(isfinite, direction) && push!(directions, direction)
            catch
            end
        end
        oldnorm = norm(residual)
        accepted = false
        for direction0 in directions
            direction = direction0 / max(1.0, maximum(abs.(direction0)) / 3.0)
            for k in 0:15
                step = 0.5^k
                unew = u - step * direction
                candidate = _bubble_trial(unew, T, x, p)
                if candidate !== nothing &&
                   norm(candidate.residual) < oldnorm * (1.0 - 1e-4 * step)
                    u = unew
                    trial = candidate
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

function _continuation_bubble(T, target, p, saturation, light)
    heavy = 3 - light
    xpure = zeros(2)
    xpure[heavy] = 1.0
    tl = _thermo(T, saturation.rhol, xpure, p)
    tv = _thermo(T, saturation.rhov, xpure, p)
    K = exp.(clamp.(tl.lnphi - tv.lnphi, -30.0, 30.0))

    destination = target[light]
    current = min(destination, 0.005)
    x = zeros(2)
    x[light] = current
    x[heavy] = 1.0 - current
    y = x .* K
    y ./= sum(y)
    result = _solve_bubble(T, x, p,
        _bubble_seed(T, x, y, saturation.rhol, saturation.rhov, p))
    if result === nothing
        for light_y in (0.1, 0.5, 0.9, 0.98)
            y[light] = light_y
            y[heavy] = 1.0 - light_y
            result = _solve_bubble(T, x, p,
                _bubble_seed(T, x, y, saturation.rhol, saturation.rhov, p))
            result !== nothing && break
        end
    end
    result === nothing && return nothing
    step = 0.025
    while current < destination - 1e-13
        next = min(destination, current + step)
        xnew = zeros(2)
        xnew[light] = next
        xnew[heavy] = 1.0 - next
        estimatedK = result.y ./ result.x
        ynew = xnew .* estimatedK
        ynew ./= sum(ynew)
        candidate = _solve_bubble(T, xnew, p,
            _bubble_seed(T, xnew, ynew, result.rhol, result.rhov, p))
        if candidate === nothing
            step *= 0.5
            step >= 2e-5 || return nothing
        else
            result = candidate
            current = next
            step = min(0.06, step * 1.3)
        end
    end
    # Solve once more at the exact normalized requested composition.
    return _solve_bubble(T, target, p,
        _bubble_seed(T, target, result.y, result.rhol, result.rhov, p))
end

function _direct_bubble(T, x, p)
    coefficient_l = _density_coefficient(T, x, p)
    for etal in (0.45, 0.35, 0.55, 0.25)
        rhol = etal / coefficient_l
        tl = _thermo(T, rhol, x, p)
        weights = x .* exp.(clamp.(tl.mu, -45.0, 30.0))
        total = sum(weights)
        total > 0.0 && isfinite(total) || continue
        yestimate = weights ./ total
        rhovestimate = rhol * total
        evestimate = rhovestimate * _density_coefficient(T, yestimate, p)
        for ev in (clamp(evestimate, 1e-6, 0.15), 0.003, 0.02, 0.07)
            rhov = ev / _density_coefficient(T, yestimate, p)
            result = _solve_bubble(T, x, p,
                _bubble_seed(T, x, yestimate, rhol, rhov, p))
            result !== nothing && return result
        end
        for y1 in (0.98, 0.9, 0.5, 0.1, 0.02)
            y = [y1, 1.0 - y1]
            for ev in (0.005, 0.04, 0.12)
                rhov = ev / _density_coefficient(T, y, p)
                result = _solve_bubble(T, x, p,
                    _bubble_seed(T, x, y, rhol, rhov, p))
                result !== nothing && return result
            end
        end
    end
    return nothing
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            pressure_residual_liquid=Inf, pressure_residual_vapor=Inf,
            fugacity_residual=[Inf, Inf],
            converged=false, message=message)
end

function _bubble_output(result)
    pressure = result.P
    return (P_Pa=pressure, y_vapor=result.y ./ sum(result.y),
            rho_liquid_mol_m3=result.rhol,
            rho_vapor_mol_m3=result.rhov,
            pressure_residual_liquid=abs(result.Pl - pressure) / pressure,
            pressure_residual_vapor=abs(result.Pv - pressure) / pressure,
            fugacity_residual=abs.(result.residual[2:3]),
            converged=true, message="Converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find binary isothermal vapor-liquid equilibrium with a specified liquid
composition. The calculation enforces pressure and both chemical-potential
equalities, requires distinct positive phase densities, and checks the
mechanical stability of both phases. No association or polar terms are used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "T_K")
    x = _composition(x_liquid)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires two components"))
    p = _parameters(2, m, sigma_A, epsilon_K, kij)
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")

    if x[1] == 0.0 || x[2] == 0.0
        saturation = _pure_saturation(T, x, p)
        saturation === nothing &&
            return _failed_bubble("No resolved pure-component saturation state")
        tl = _thermo(T, saturation.rhol, x, p)
        tv = _thermo(T, saturation.rhov, x, p)
        pressure = (tl.P + tv.P) / 2.0
        active = x[1] > 0.0 ? 1 : 2
        residual = abs(log(saturation.rhol / saturation.rhov) +
                       tl.mu[active] - tv.mu[active])
        pressure > 0.0 && residual < 1e-7 ||
            return _failed_bubble("Pure-component saturation residual did not converge")
        return (P_Pa=pressure, y_vapor=copy(x),
                rho_liquid_mol_m3=saturation.rhol,
                rho_vapor_mol_m3=saturation.rhov,
                pressure_residual_liquid=abs(tl.P - pressure) / pressure,
                pressure_residual_vapor=abs(tv.P - pressure) / pressure,
                fugacity_residual=[residual, residual],
                converged=true, message="Converged pure-component endpoint")
    end

    # The ordering is only a seed heuristic. Both choices are attempted;
    # the EOS and the final equilibrium equations are unchanged.
    score = p.epsilon .* (1.0 .+ p.m)
    first_heavy = argmax(score)
    for heavy in (first_heavy, 3 - first_heavy)
        xpure = zeros(2)
        xpure[heavy] = 1.0
        saturation = _pure_saturation(T, xpure, p)
        saturation === nothing && continue
        result = _continuation_bubble(T, x, p, saturation, 3 - heavy)
        result !== nothing && return _bubble_output(result)
    end

    result = _direct_bubble(T, x, p)
    result !== nothing && return _bubble_output(result)
    return _failed_bubble("No distinct mechanically stable vapor-liquid solution converged")
end

end