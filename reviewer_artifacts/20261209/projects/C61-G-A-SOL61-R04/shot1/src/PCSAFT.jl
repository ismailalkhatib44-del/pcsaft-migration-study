module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_SCAN_MAX = ETA_MAX * (1.0 - 1.0e-9)

# Gross's full-precision coefficients. The integer factors in B reproduce
# the original Fortran coefficients, rather than rounded printed values.
const A = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)
const B = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218,
     -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114, 3.0 * 1.29752244631769,
     -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162, -4.0 * 4.30386791194303,
     4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499,
     -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698, -6.0 * 26.9710769414608,
     6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685, -7.0 * 23.6010990650801,
     -7.0 * 4.23812936930675)
)

# A scalar second-order forward derivative. It is deliberately private:
# the public API uses ordinary Float64 inputs and outputs.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end
Jet(a::Real) = Jet(Float64(a), 0.0, 0.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = Jet(a) - b
Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd
)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a
Base.inv(a::Jet) = Jet(
    1.0 / a.v,
    -a.d / a.v^2,
    2.0 * a.d^2 / a.v^3 - a.dd / a.v^2
)
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = Jet(a.v / b, a.d / b, a.dd / b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    Jet(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd +
            n * (n - 1) * a.v^(n - 2) * a.d^2
    )
end

function Base.exp(a::Jet)
    e = exp(a.v)
    Jet(e, e * a.d, e * (a.dd + a.d^2))
end
Base.log(a::Jet) = Jet(
    log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2
)
Base.log1p(a::Jet) = Jet(
    log1p(a.v), a.d / (1.0 + a.v),
    a.dd / (1.0 + a.v) - (a.d / (1.0 + a.v))^2
)

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    Float64.(collect(v))
end

function _positive_scalar(v, label)
    a = Float64(v)
    (isfinite(a) && a > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    a
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive_scalar(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(DimensionMismatch("parameter vectors must match composition"))
    all(v -> isfinite(v) && v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(xx)
    isapprox(total, 1.0; atol=1.0e-8, rtol=0.0) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= total
    for (values, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(v -> isfinite(v) && v > 0.0, values) ||
            throw(ArgumentError("$label values must be finite and positive"))
    end
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = average
            kk[j, i] = average
        end
    end
    t, xx, mm, ss, ee, kk
end

function _mass(M, n)
    masses = _vector(M, "molar_mass_g_mol")
    length(masses) == n ||
        throw(DimensionMismatch("molar masses must match composition"))
    all(v -> isfinite(v) && v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    masses
end

function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    mbar = 0.0
    for i in 1:n
        mbar += x[i] * m[i]
    end
    q = ntuple(4) do j
        value = 0.0
        for i in 1:n
            value += x[i] * m[i] * d[i]^(j - 1)
        end
        (pi / 6.0) * value
    end
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    ac = ntuple(j -> A[j][1] + f1 * A[j][2] + f2 * A[j][3], 7)
    bc = ntuple(j -> B[j][1] + f1 * B[j][2] + f2 * B[j][3], 7)
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) *
              (1.0 - kij[i, j]) / T
        factor = x[i] * x[j] * m[i] * m[j] * sij^3
        order1 += factor * eij
        order2 += factor * eij^2
    end
    (T=T, x=x, m=m, d=d, mbar=mbar, q=q,
     ac=ac, bc=bc, order1=order1, order2=order2)
end

function _polynomial(c, z)
    value = c[7]
    for j in 6:-1:1
        value = value * z + c[j]
    end
    value
end

# Residual Helmholtz energy divided by RT, per mole of molecules.
# rho is externally in mol/m^3; r is internally in molecules/angstrom^3.
# The moment-ratio form avoids all division by density at rho = 0.
function _energy(rho, p)
    r = rho * NUMBER_DENSITY_FACTOR
    q0, q1, q2, q3 = p.q
    eta = r * q3
    w = 1.0 - eta
    z2 = r * q2
    ahs = 3.0 * q1 * q2 / q0 * r / w +
          q2^3 / (q0 * q3) * r / w^2 +
          (q2^3 / (q0 * q3^2) - 1.0) * log1p(-eta)
    chain = 0.0
    for i in eachindex(p.x)
        b = p.d[i] / 2.0
        gminus1 = eta / w + 3.0 * b * z2 / w^2 +
                  2.0 * (b * z2)^2 / w^3
        chain -= p.x[i] * (p.m[i] - 1.0) * log1p(gminus1)
    end
    ahc = p.mbar * ahs + chain
    I1 = _polynomial(p.ac, eta)
    I2 = _polynomial(p.bc, eta)
    # The expanded RHS of the printed A.11 requires this reciprocal.
    C1 = 1.0 / (
        1.0 + p.mbar * (8.0 * eta - 2.0 * eta^2) / w^4 +
        (1.0 - p.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (w * (2.0 - eta))^2
    )
    adisp = -2.0 * pi * r * I1 * p.order1 -
            pi * r * p.mbar * C1 * I2 * p.order2
    ahc + adisp
end

function _eos(p, rho::Float64)
    a = _energy(Jet(rho, 1.0, 0.0), p)
    Z = 1.0 + rho * a.d
    pressure = rho * R * p.T * Z
    slope = R * p.T * (1.0 + 2.0 * rho * a.d + rho^2 * a.dd)
    pressure, Z, a.v, slope
end

_eta_factor(p) = NUMBER_DENSITY_FACTOR * p.q[4]
_eos_eta(p, eta) = _eos(p, Float64(eta / _eta_factor(p)))

function _slope_zero(p, left, right)
    fl = _eos_eta(p, left)[4]
    for iteration in 1:90
        middle = (left + right) / 2.0
        fm = _eos_eta(p, middle)[4]
        if fm == 0.0 || right - left < 2.0e-14
            return middle
        end
        if signbit(fl) == signbit(fm)
            left = middle
            fl = fm
        else
            right = middle
        end
    end
    (left + right) / 2.0
end

# Locate stationary pressures first, then solve on monotone intervals.
# This also resolves two pressure roots close to a spinodal.
function _structure(p)
    points = Float64[0.0]
    for z in range(log(1.0e-12), log(0.03); length=70)
        push!(points, exp(z))
    end
    for i in 1:600
        push!(points, ETA_SCAN_MAX * i / 600.0)
    end
    sort!(points)
    unique!(points)
    stationary = Float64[]
    previous_eta = points[1]
    previous_slope = _eos_eta(p, previous_eta)[4]
    for eta in points[2:end]
        slope = _eos_eta(p, eta)[4]
        if isfinite(slope) && isfinite(previous_slope)
            if slope == 0.0
                push!(stationary, eta)
            elseif signbit(slope) != signbit(previous_slope)
                push!(stationary, _slope_zero(p, previous_eta, eta))
            end
        end
        previous_eta = eta
        previous_slope = slope
    end
    sort!(stationary)
    filtered = Float64[]
    for eta in stationary
        if 0.0 < eta < ETA_SCAN_MAX &&
           (isempty(filtered) || eta - filtered[end] > 1.0e-11)
            push!(filtered, eta)
        end
    end
    bounds = vcat(0.0, filtered, ETA_SCAN_MAX)
    minima = Float64[]
    maxima = Float64[]
    for j in 2:(length(bounds) - 1)
        sl = _eos_eta(p, (bounds[j - 1] + bounds[j]) / 2.0)[4]
        sr = _eos_eta(p, (bounds[j] + bounds[j + 1]) / 2.0)[4]
        sl < 0.0 && sr > 0.0 && push!(minima, bounds[j])
        sl > 0.0 && sr < 0.0 && push!(maxima, bounds[j])
    end
    (bounds=bounds, minima=minima, maxima=maxima,
     pressures=[_eos_eta(p, eta)[1] for eta in bounds])
end

function _solve_interval(p, pressure, left, right)
    eta = (left + right) / 2.0
    tolerance = max(1.0e-6, 2.0e-11 * pressure)
    for iteration in 1:120
        calculated, Z, a, slope = _eos_eta(p, eta)
        residual = calculated - pressure
        abs(residual) <= tolerance && return eta / _eta_factor(p)
        if residual > 0.0
            right = eta
        else
            left = eta
        end
        candidate = eta - residual * _eta_factor(p) / slope
        if !isfinite(candidate) || !(left < candidate < right)
            candidate = (left + right) / 2.0
        end
        if candidate == eta
            return eta / _eta_factor(p)
        end
        eta = candidate
    end
    eta / _eta_factor(p)
end

function _roots(p, pressure, structure=_structure(p))
    roots = Float64[]
    b = structure.bounds
    for j in 1:(length(b) - 1)
        left, right = b[j], b[j + 1]
        _eos_eta(p, (left + right) / 2.0)[4] > 0.0 || continue
        pl, pr = structure.pressures[j], structure.pressures[j + 1]
        if pl <= pressure <= pr
            rho = _solve_interval(p, pressure, left, right)
            calculated, Z, a, slope = _eos(p, rho)
            if isfinite(calculated) && Z > 0.0 && slope > 0.0 &&
               abs(calculated - pressure) <= max(1.0e-5, pressure * 2.0e-9)
                if isempty(roots) || abs(rho - roots[end]) >
                   1.0e-8 * max(rho, 1.0)
                    push!(roots, rho)
                end
            end
        end
    end
    sort!(roots)
end

function _chemical(p, rho, T, x, m, sigma, epsilon, kij)
    pressure, Z, a, slope = _eos(p, Float64(rho))
    (isfinite(Z) && Z > 0.0) || return nothing
    n = length(x)
    ax = zeros(n)
    # These are unconstrained mole-fraction derivatives at fixed T,rho.
    # Normalizing the perturbed composition here would change A.33.
    for k in 1:n
        xd = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        ax[k] = _energy(rho, _prepare(T, xd, m, sigma, epsilon, kij)).d
    end
    weighted = dot(x, ax)
    lnphi = [a + Z - 1.0 + ax[k] - weighted - log(Z) for k in 1:n]
    all(isfinite, lnphi) || return nothing
    (rho=rho, P=pressure, Z=Z, a=a, slope=slope, lnphi=lnphi,
     g_reduced=a + Z - 1.0 - log(Z))
end

function _failed_state(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
     phi=fill(NaN, n), lnphi=fill(NaN, n),
     converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT EOS at a fixed molar
density. Density zero is supported as the exact ideal-gas limit.
Negative calculated pressures are returned for states inside the EOS's
tensile region; `mechanically_stable` reports the pressure slope.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _prepare(T, xx, mm, ss, ee, kk)
    eta = rho * _eta_factor(p)
    eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the segment close-packing limit"))
    pressure, Z, a, slope = _eos(p, rho)
    valid = all(isfinite, (pressure, Z, a, slope))
    (P_Pa=pressure, Z=Z, Ares_J_mol=R * T * a,
     converged=valid, eta=eta, dP_drho=slope,
     mechanically_stable=slope > 0.0,
     message=valid ? "evaluated" : "nonfinite EOS evaluation")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve density and return residual properties and fugacity coefficients.
`phase` is "vapor", "liquid", or "stable". The first two choose the lowest
and highest mechanically stable density roots; "stable" minimizes Gibbs
energy among density roots at the specified composition.

`Sres_J_mol_K` compares with an ideal gas at the same T and density,
matching the supplied public entropy references. `Sres_TP_J_mol_K`
compares with an ideal gas at the same T and pressure (paper A.47).
`Gres_J_mol` uses the T,P reference and equals Hres - T*Sres_TP.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive_scalar(P_Pa, "pressure")
    masses = _mass(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _prepare(T, xx, mm, ss, ee, kk)
    roots = _roots(p, pressure)
    isempty(roots) &&
        return _failed_state(length(xx), "no mechanically stable density root")
    rho = branch == "vapor" ? first(roots) : last(roots)
    if branch == "stable"
        best = Inf
        for candidate in roots
            pc, Z, a, slope = _eos(p, candidate)
            g = a + Z - 1.0 - log(Z)
            if g < best
                best = g
                rho = candidate
            end
        end
    end
    chemical = _chemical(p, rho, T, xx, mm, ss, ee, kk)
    chemical === nothing &&
        return _failed_state(length(xx), "nonfinite chemical potential")
    aT = _energy(rho, _prepare(Jet(T, 1.0, 0.0), xx, mm, ss, ee, kk)).d
    a, Z = chemical.a, chemical.Z
    H = R * T * (-T * aT + Z - 1.0)
    # The supplied entropy references use the same T,v ideal-gas
    # reference as Ares: Sres = -(d Ares/dT) at fixed density.
    # Paper A.47 gives the separate T,P conversion by adding R*log(Z).
    S = R * (-T * aT - a)
    S_TP = S + R * log(Z)
    G = R * T * (a + Z - 1.0 - log(Z))
    all(isfinite, (aT, H, S, S_TP, G)) ||
        return _failed_state(length(xx), "nonfinite caloric properties")
    (rho_mol_m3=rho, rho_mass_kg_m3=rho * dot(xx, masses) / 1000.0,
     Z=Z, Ares_J_mol=R * T * a, Hres_J_mol=H,
     Sres_J_mol_K=S, Sres_TP_J_mol_K=S_TP, Gres_J_mol=G,
     phi=exp.(chemical.lnphi), lnphi=chemical.lnphi,
     P_Pa=chemical.P, pressure_residual=(chemical.P - pressure) / pressure,
     eta=rho * _eta_factor(p), dP_drho=chemical.slope,
     density_root_count=length(roots), converged=true, message="converged")
end

function _failed_bubble(message)
    (P_Pa=NaN, y_vapor=fill(NaN, 2),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

function _logsum(v)
    largest = maximum(v)
    largest + log(sum(exp(z - largest) for z in v))
end

function _logistic(v)
    if v >= 0.0
        1.0 / (1.0 + exp(-v))
    else
        e = exp(v)
        e / (1.0 + e)
    end
end

_logit(y) = log(y) - log1p(-y)

function _bubble_residual(u, v, data)
    (isfinite(u) && isfinite(v) && abs(v) <= 32.0 &&
     data.umin <= u <= data.umax) || return nothing
    pressure = exp(u)
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]
    lr = _roots(data.pL, pressure, data.structureL)
    isempty(lr) && return nothing
    rhoL = last(lr)
    if !isempty(data.structureL.minima)
        rhoL * _eta_factor(data.pL) >
            last(data.structureL.minima) || return nothing
    end
    pV = _prepare(data.T, y, data.m, data.sigma, data.epsilon, data.kij)
    vr = _roots(pV, pressure)
    isempty(vr) && return nothing
    rhoV = first(vr)
    rhoL > rhoV * (1.0 + 1.0e-6) || return nothing
    L = _chemical(data.pL, rhoL, data.T, data.x, data.m,
                  data.sigma, data.epsilon, data.kij)
    V = _chemical(pV, rhoV, data.T, y, data.m,
                  data.sigma, data.epsilon, data.kij)
    (L === nothing || V === nothing) && return nothing
    residual = [log(data.x[i]) + L.lnphi[i] -
                log(y[i]) - V.lnphi[i] for i in 1:2]
    all(isfinite, residual) || return nothing
    (r=residual, L=L, V=V, P=pressure, y=y)
end

function _line_search(u, v, step, current, data)
    factor = max(1.0, abs(step[1]) / 0.8, abs(step[2]) / 2.0)
    du, dv = step[1] / factor, step[2] / factor
    oldscore = dot(current.r, current.r)
    alpha = 1.0
    for iteration in 1:18
        unew, vnew = u + alpha * du, v + alpha * dv
        trial = _bubble_residual(unew, vnew, data)
        if trial !== nothing &&
           dot(trial.r, trial.r) < oldscore * (1.0 - 1.0e-4 * alpha)
            return (u=unew, v=vnew, current=trial)
        end
        alpha *= 0.5
    end
    nothing
end

function _bubble_attempt(pressure, y1, data)
    u = log(pressure)
    v = _logit(clamp(y1, 1.0e-12, 1.0 - 1.0e-12))
    current = _bubble_residual(u, v, data)
    current === nothing && return nothing
    for iteration in 1:80
        if maximum(abs.(current.r)) < 2.0e-9 &&
           current.L.rho > current.V.rho * (1.0 + 1.0e-4)
            return merge(current, (iterations=iteration,))
        end
        J = zeros(2, 2)
        usable = true
        h = 2.0e-5
        for j in 1:2
            plus = _bubble_residual(u + (j == 1 ? h : 0.0),
                                    v + (j == 2 ? h : 0.0), data)
            minus = _bubble_residual(u - (j == 1 ? h : 0.0),
                                     v - (j == 2 ? h : 0.0), data)
            if plus !== nothing && minus !== nothing
                J[:, j] = (plus.r - minus.r) / (2.0 * h)
            elseif plus !== nothing
                J[:, j] = (plus.r - current.r) / h
            elseif minus !== nothing
                J[:, j] = (current.r - minus.r) / h
            else
                usable = false
            end
        end
        accepted = nothing
        if usable && all(isfinite, J) && abs(det(J)) > 1.0e-14
            step = -(J \ current.r)
            if all(isfinite, step)
                accepted = _line_search(u, v, step, current, data)
            end
        end
        if accepted === nothing
            # Standard fugacity-ratio substitution supplies a second
            # direction if the Newton matrix or its line search fails.
            weights = log.(current.y) + current.r
            logS = _logsum(weights)
            newy = clamp(exp(weights[1] - logS), 1.0e-12, 1.0 - 1.0e-12)
            step = [logS, _logit(newy) - v]
            accepted = _line_search(u, v, step, current, data)
        end
        accepted === nothing && return nothing
        u, v, current = accepted.u, accepted.v, accepted.current
    end
    nothing
end

function _bubble_output(result, x, masses)
    (P_Pa=result.P, y_vapor=result.y,
     rho_liquid_mol_m3=result.L.rho,
     rho_vapor_mol_m3=result.V.rho,
     rho_liquid_mass_kg_m3=result.L.rho * dot(x, masses) / 1000.0,
     rho_vapor_mass_kg_m3=result.V.rho * dot(result.y, masses) / 1000.0,
     lnphi_liquid=result.L.lnphi, lnphi_vapor=result.V.lnphi,
     pressure_residual_liquid=(result.L.P - result.P) / result.P,
     pressure_residual_vapor=(result.V.P - result.P) / result.P,
     fugacity_log_residual=result.r,
     iterations=result.iterations, converged=true, message="converged")
end

# Pure-composition binary endpoints are solved as saturation problems;
# zero mole fractions never enter logarithms.
function _endpoint_bubble(data, masses)
    st = data.structureL
    (isempty(st.maxima) || isempty(st.minima)) &&
        return _failed_bubble("no subcritical saturation branches")
    ptop = _eos_eta(data.pL, first(st.maxima))[1]
    pbottom = max(0.0, _eos_eta(data.pL, last(st.minima))[1])
    ptop > pbottom ||
        return _failed_bubble("no positive saturation-pressure interval")
    gap = ptop - pbottom
    lower = max(pbottom + gap * 1.0e-8, ptop * 1.0e-12)
    upper = ptop - gap * 1.0e-8
    lower < upper ||
        return _failed_bubble("saturation interval is unresolved")
    active = data.x[1] > 0.0 ? 1 : 2
    function sample(u)
        pressure = exp(u)
        roots = _roots(data.pL, pressure, st)
        length(roots) >= 2 || return nothing
        L = _chemical(data.pL, last(roots), data.T, data.x, data.m,
                      data.sigma, data.epsilon, data.kij)
        V = _chemical(data.pL, first(roots), data.T, data.x, data.m,
                      data.sigma, data.epsilon, data.kij)
        (L === nothing || V === nothing) && return nothing
        residual = L.lnphi[active] - V.lnphi[active]
        (r=[residual, residual], L=L, V=V, P=pressure, y=copy(data.x))
    end
    previous = nothing
    previous_u = log(lower)
    for u in range(log(lower), log(upper); length=100)
        current = sample(u)
        current === nothing && continue
        if abs(current.r[1]) < 2.0e-9 &&
           current.L.rho > current.V.rho * (1.0 + 1.0e-4)
            return _bubble_output(merge(current, (iterations=0,)),
                                  data.x, masses)
        end
        if previous !== nothing &&
           signbit(current.r[1]) != signbit(previous.r[1])
            left, right = previous_u, u
            left_residual = previous.r[1]
            for iteration in 1:90
                middle = (left + right) / 2.0
                trial = sample(middle)
                trial === nothing &&
                    return _failed_bubble("lost saturation branches")
                if abs(trial.r[1]) < 2.0e-9 &&
                   trial.L.rho > trial.V.rho * (1.0 + 1.0e-4)
                    return _bubble_output(
                        merge(trial, (iterations=iteration,)), data.x, masses)
                end
                if signbit(trial.r[1]) == signbit(left_residual)
                    left = middle
                    left_residual = trial.r[1]
                else
                    right = middle
                end
            end
            return _failed_bubble("saturation residual did not converge")
        end
        previous, previous_u = current, u
    end
    _failed_bubble("could not bracket saturation fugacity equality")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a binary isothermal bubble point by enforcing component fugacity
equality and pressure equality. No compound database or reference-case
identification is used. A failed or unresolved phase split is returned
with `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    masses = _mass(molar_mass_g_mol, 2)
    pL = _prepare(T, xx, mm, ss, ee, kk)
    structureL = _structure(pL)
    scale = R * T / _eta_factor(pL)
    (isfinite(scale) && scale > 0.0) ||
        return _failed_bubble("nonfinite pressure scale")
    data = (T=T, x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk,
            pL=pL, structureL=structureL,
            umin=log(max(1.0e-8, scale * 1.0e-14)),
            umax=log(scale * 30.0))
    if any(==(0.0), xx)
        return _endpoint_bubble(data, masses)
    end
    minimum_pressure = isempty(structureL.minima) ? 0.0 :
        max(0.0, _eos_eta(pL, last(structureL.minima))[1])
    floor_pressure = max(1.0e-6, minimum_pressure + 1.0e-5 * scale)
    volatile_seed = mm[1] * ee[1] <= mm[2] * ee[2] ? 0.97 : 0.03
    # Pressure starts are dimensionless multiples of the molecular EOS
    # scale, independent of component names and public case identifiers.
    for fraction in (0.005, 0.02, 0.05, 0.1, 0.2, 0.001, 0.4)
        pressure = max(fraction * scale, floor_pressure + 0.001 * scale)
        pressure < exp(data.umax) || continue
        roots = _roots(pL, pressure, structureL)
        isempty(roots) && continue
        rho = last(roots)
        if !isempty(structureL.minima)
            rho * _eta_factor(pL) > last(structureL.minima) || continue
        end
        L = _chemical(pL, rho, T, xx, mm, ss, ee, kk)
        L === nothing && continue
        weights = log.(xx) + L.lnphi
        logS = _logsum(weights)
        yseed = clamp(exp(weights[1] - logS), 1.0e-10, 1.0 - 1.0e-10)
        estimate = clamp(pressure * exp(clamp(logS, -20.0, 20.0)),
                         floor_pressure, scale * 20.0)
        for (start_pressure, start_y) in (
            (estimate, yseed), (pressure, yseed), (pressure, volatile_seed)
        )
            result = _bubble_attempt(start_pressure, start_y, data)
            result === nothing || return _bubble_output(result, xx, masses)
        end
    end
    _failed_bubble("no distinct bubble point converged from the pressure starts")
end

end