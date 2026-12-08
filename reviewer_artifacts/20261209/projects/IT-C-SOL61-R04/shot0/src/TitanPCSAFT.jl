module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const COMPLEX_STEP = 1.0e-20
const ETA_MAX = 1.0 - 1.0e-8

# Gross and Sadowski (2001), Table 1. Tuple indices correspond to powers 0:6.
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

struct Fluid
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(value)
    (isfinite(z) && z > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _fluid(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(DimensionMismatch("parameter vectors and x must have equal lengths"))
    all(t -> 0.0 <= t <= 1.0, xx) ||
        throw(ArgumentError("mole fractions must lie between zero and one"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(t -> t > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    ktol = 1.0e-12 * max(1.0, maximum(abs.(kk)))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= ktol ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kk = (kk + transpose(kk)) / 2.0
    for i in 1:n
        kk[i, i] = 0.0
    end
    return Fluid(xx, mm, ss, ee, kk)
end

function _masses(mass, n)
    a = _vector(mass, "molar_mass_g_mol")
    length(a) == n ||
        throw(DimensionMismatch("molar masses and x must have equal lengths"))
    all(t -> t > 0.0, a) ||
        throw(ArgumentError("molar masses must be positive"))
    return a ./ 1000.0
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = String(phase)
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

# Real log1p retains dilute-limit accuracy. The complex version is analytic
# and retains the infinitesimal imaginary perturbation used for derivatives.
_l1p(z::Real) = log1p(z)
_l1p(z::Complex) = log(one(z) + z)

# An isotherm stores temperature- and composition-dependent quantities.
# This function also accepts complex T or x for derivative propagation.
function _isotherm(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    M0 = sum(x[i] * m[i] for i in 1:n)
    M1 = sum(x[i] * m[i] * d[i] for i in 1:n)
    M2 = sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    M3 = sum(x[i] * m[i] * d[i]^3 for i in 1:n)
    b = (pi / 6.0) * N_A * ANGSTROM3 * M3
    q12 = M1 * M2 / (M0 * M3)
    q3 = M2^3 / (M0 * M3^2)
    contact = [0.5 * d[i] * M2 / M3 for i in 1:n]
    chain = [x[i] * (m[i] - 1.0) for i in 1:n]
    f1 = (M0 - 1.0) / M0
    f2 = f1 * (M0 - 2.0) / M0
    ac = [A0[j] + f1 * A1[j] + f2 * A2[j] for j in 1:7]
    bc = [B0[j] + f1 * B1[j] + f2 * B2[j] for j in 1:7]
    S1 = zero(T + x[1])
    S2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        S1 += weight * eij
        S2 += weight * eij^2
    end
    return (T=T, b=b, mbar=M0, q12=q12, q3=q3,
            contact=contact, chain=chain, ac=ac, bc=bc,
            disp1=12.0 * S1 / M3, disp2=6.0 * M0 * S2 / M3)
end

_isotherm(T, f::Fluid) =
    _isotherm(T, f.x, f.m, f.sigma, f.epsilon, f.kij)

function _check_curve(c)
    (isfinite(c.b) && c.b > 0.0 && isfinite(c.mbar)) ||
        throw(ArgumentError("parameters exceed the supported floating-point range"))
    return c
end

# Returns a = Ares/(RT) and the full compressibility factor Z.
# Moment ratios avoid the 0/0 expressions in the original BMCSL formula.
function _eta_eos(c, eta)
    w = 1.0 - eta
    ahs = 3.0 * c.q12 * eta / w +
          c.q3 * eta / w^2 + (c.q3 - 1.0) * _l1p(-eta)
    zhs = eta / w + 3.0 * c.q12 * eta / w^2 +
          c.q3 * eta^2 * (3.0 - eta) / w^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.chain)
        h = c.contact[i]
        gm1 = eta / w + 3.0 * h * eta / w^2 +
              2.0 * h^2 * eta^2 / w^3
        g = 1.0 + gm1
        rdg = eta / w^2 +
              h * (3.0 * eta / w^2 + 6.0 * eta^2 / w^3) +
              h^2 * (4.0 * eta^2 / w^3 + 6.0 * eta^3 / w^4)
        ahc -= c.chain[i] * _l1p(gm1)
        zhc -= c.chain[i] * rdg / g
    end
    C1 = inv(1.0 +
             c.mbar * (8.0 * eta - 2.0 * eta^2) / w^4 +
             (1.0 - c.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (w^2 * (2.0 - eta)^2))
    C2 = -C1^2 *
         (c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / w^5 +
          (1.0 - c.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (w^3 * (2.0 - eta)^3))
    I1 = zero(eta + c.mbar)
    I2 = zero(eta + c.mbar)
    D1 = zero(eta + c.mbar)
    D2 = zero(eta + c.mbar)
    power = one(eta)
    for j in 1:7
        I1 += c.ac[j] * power
        I2 += c.bc[j] * power
        D1 += j * c.ac[j] * power
        D2 += j * c.bc[j] * power
        power *= eta
    end
    adisp = -c.disp1 * eta * I1 - c.disp2 * eta * C1 * I2
    zdisp = -c.disp1 * eta * D1 -
            c.disp2 * eta * (C1 * D2 + C2 * eta * I2)
    return ahc + adisp, 1.0 + zhc + zdisp
end

function _a_rho(T, rho, x, f)
    c = _isotherm(T, x, f.m, f.sigma, f.epsilon, f.kij)
    return _eta_eos(c, rho * c.b)[1]
end

function _pressure_eta(c, eta)
    Z = _eta_eos(c, eta)[2]
    return (R * c.T / c.b) * eta * Z
end

# The kernel is analytic inside 0 <= eta < 1. Complex-step differentiation
# avoids subtraction of nearby pressures when locating spinodals.
function _dp_eta(c, eta)
    return imag(_pressure_eta(c, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP
end

_signchange(a, b) = (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0)

function _bisect_scalar(fun, lo, hi, flo, fhi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    for iteration in 1:90
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && return mid
        fm = fun(mid)
        isfinite(fm) || return NaN
        fm == 0.0 && return mid
        if _signchange(flo, fm)
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
        hi - lo <= 4.0 * eps(Float64) * max(abs(mid), 1.0e-8) &&
            return lo + 0.5 * (hi - lo)
    end
    return lo + 0.5 * (hi - lo)
end

function _golden_extremum(fun, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    p = hi - ratio * (hi - lo)
    q = lo + ratio * (hi - lo)
    fp = fun(p)
    fq = fun(q)
    for iteration in 1:48
        if fp < fq
            hi = q
            q = p
            fq = fp
            p = hi - ratio * (hi - lo)
            fp = fun(p)
        else
            lo = p
            p = q
            fp = fq
            q = lo + ratio * (hi - lo)
            fq = fun(q)
        end
    end
    return lo + 0.5 * (hi - lo)
end

# Enumerate stationary points before solving P(rho)=P. Refining local extrema
# of dP/deta also detects a narrow negative-slope pocket near a critical point.
function _spinodals(c)
    grid = vcat([0.0],
                exp.(collect(range(log(1.0e-12), log(0.03), length=80))),
                collect(range(0.03, 0.98, length=321)),
                [0.99, 0.999, 0.9999, 0.99999, 0.999999,
                 0.9999999, ETA_MAX])
    sort!(grid)
    unique!(grid)
    slopes = [_dp_eta(c, t) for t in grid]
    all(isfinite, slopes) || return nothing
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            push!(extra, _golden_extremum(t -> _dp_eta(c, t),
                                         grid[i - 1], grid[i + 1]))
        elseif slopes[i] > slopes[i - 1] && slopes[i] > slopes[i + 1]
            push!(extra, _golden_extremum(t -> -_dp_eta(c, t),
                                         grid[i - 1], grid[i + 1]))
        end
    end
    append!(grid, extra)
    sort!(grid)
    unique!(grid)
    slopes = [_dp_eta(c, t) for t in grid]
    cuts = Float64[0.0]
    for i in 1:(length(grid) - 1)
        a = slopes[i]
        b = slopes[i + 1]
        if !isfinite(a) || !isfinite(b)
            return nothing
        elseif a == 0.0 && grid[i] > 0.0
            push!(cuts, grid[i])
        elseif _signchange(a, b)
            root = _bisect_scalar(t -> _dp_eta(c, t),
                                   grid[i], grid[i + 1], a, b)
            isfinite(root) || return nothing
            push!(cuts, root)
        end
    end
    push!(cuts, ETA_MAX)
    sort!(cuts)
    unique!(cuts)
    return cuts
end

function _solve_pressure(c, P, lo, hi)
    flo = _pressure_eta(c, lo) - P
    fhi = _pressure_eta(c, hi) - P
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    eta = clamp(P * c.b / (R * c.T),
                lo + 0.1 * (hi - lo), hi - 0.1 * (hi - lo))
    best = eta
    besterror = Inf
    for iteration in 1:110
        residual = _pressure_eta(c, eta) - P
        isfinite(residual) || return NaN
        if abs(residual) < besterror
            best = eta
            besterror = abs(residual)
        end
        abs(residual) <= max(1.0e-6, 1.0e-11 * P) && return eta
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        slope = _dp_eta(c, eta)
        trial = eta - residual / slope
        if !isfinite(trial) || slope <= 0.0 || !(lo < trial < hi)
            trial = lo + 0.5 * (hi - lo)
        end
        (trial == eta || trial == lo || trial == hi) && return best
        eta = trial
    end
    return best
end

function _roots(c, P, cuts=nothing)
    bounds = cuts === nothing ? _spinodals(c) : cuts
    bounds === nothing && return Float64[]
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo = bounds[i]
        hi = bounds[i + 1]
        _dp_eta(c, lo + 0.5 * (hi - lo)) > 0.0 || continue
        plo = _pressure_eta(c, lo)
        phi = _pressure_eta(c, hi)
        (isfinite(plo) && isfinite(phi) && plo <= P <= phi) || continue
        eta = _solve_pressure(c, P, lo, hi)
        (isfinite(eta) && 0.0 < eta < 1.0 && _dp_eta(c, eta) > 0.0) ||
            continue
        error = abs(_pressure_eta(c, eta) - P)
        error <= max(1.0e-4, 1.0e-7 * P) || continue
        if isempty(roots) || abs(eta - roots[end]) > 1.0e-10 * max(eta, roots[end])
            push!(roots, eta)
        end
    end
    return roots
end

function _composition_derivatives(f, T, rho)
    derivatives = zeros(length(f.x))
    for i in eachindex(f.x)
        xc = ComplexF64.(f.x)
        xc[i] += complex(0.0, COMPLEX_STEP)
        derivatives[i] = imag(_a_rho(T, rho, xc, f)) / COMPLEX_STEP
    end
    return derivatives
end

function _phase_at(f, T, P, phase, c=_isotherm(T, f), cuts=nothing)
    roots = _roots(c, P, cuts)
    isempty(roots) && return nothing
    index = 1
    if phase == "liquid"
        index = length(roots)
    elseif phase == "stable"
        bestg = Inf
        for i in eachindex(roots)
            eta = roots[i]
            a, Zdensity = _eta_eos(c, eta)
            Zpressure = P * c.b / (eta * R * T)
            gres = a + Zdensity - 1.0 - log(Zpressure)
            if gres < bestg
                bestg = gres
                index = i
            end
        end
    end
    eta = roots[index]
    rho = eta / c.b
    a, Zdensity = _eta_eos(c, eta)
    # Using the prescribed pressure in log(Z) remains well conditioned for
    # a nearly incompressible liquid at very small positive pressure.
    Z = P / (rho * R * T)
    da = _composition_derivatives(f, T, rho)
    weighted = sum(f.x .* da)
    lnphi = [a + Z - 1.0 + da[i] - weighted - log(Z)
             for i in eachindex(f.x)]
    (isfinite(a) && isfinite(Z) && Z > 0.0 && all(isfinite, lnphi)) ||
        return nothing
    return (rho=rho, eta=eta, Z=Z, a=a, lnphi=lnphi,
            Pcalc=rho * R * T * Zdensity)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at prescribed molar density. Returns pressure in Pa,
the full Z, residual molar Helmholtz energy in J/mol, and convergence status.
Zero density returns the ideal-gas limit. Packing fractions >= 1 are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    f = _fluid(x, m, sigma_A, epsilon_K, kij)
    c = _check_curve(_isotherm(T, f))
    eta = rho * c.b
    eta < 1.0 ||
        throw(DomainError(rho, "density gives a packing fraction >= 1"))
    a, Z = _eta_eos(c, eta)
    P = rho * R * T * Z
    good = isfinite(a) && isfinite(Z) && isfinite(P)
    return (P_Pa=P, Z=Z, Ares_J_mol=R * T * a,
            packing_fraction=eta, converged=good,
            message=good ? "ok" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Homogeneous state with phase equal to "stable", "vapor", or "liquid".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the root with the smallest molar Gibbs energy at fixed x.

Ares and Sres use an ideal gas at the same T, density, and composition.
Hres uses ideal-gas enthalpy at the same T and composition.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    f = _fluid(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(f.x))
    ph = _phase(phase)
    c = _check_curve(_isotherm(T, f))
    state = _phase_at(f, T, P, ph, c)
    state === nothing &&
        return _failed_state(length(f.x), "no resolved mechanically stable density root")
    aT = imag(_a_rho(complex(T, COMPLEX_STEP), state.rho, f.x, f)) /
         COMPLEX_STEP
    A = R * T * state.a
    S = -R * (state.a + T * aT)
    H = R * T * (state.Z - 1.0 - T * aT)
    all(isfinite, (A, S, H)) ||
        return _failed_state(length(f.x), "nonfinite thermodynamic derivative")
    return (rho_mol_m3=state.rho,
            rho_mass_kg_m3=state.rho * sum(f.x .* masses),
            Z=state.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            lnphi=state.lnphi, packing_fraction=state.eta,
            P_calculated_Pa=state.Pcalc,
            pressure_residual_Pa=state.Pcalc - P,
            converged=true, message="ok")
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _logistic_pair(z)
    if z >= 0.0
        t = exp(-z)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(z)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _with_x(f, x)
    return Fluid(x, f.m, f.sigma, f.epsilon, f.kij)
end

_distinct(L, V) = L.rho > V.rho * (1.0 + 1.0e-5)

# At fixed P solve the difference of the two log-fugacity equations.
# The remaining scalar g is the common log-fugacity mismatch.
function _bubble_inner(f, T, P, liquidcurve, liquidcuts)
    L = _phase_at(f, T, P, "liquid", liquidcurve, liquidcuts)
    L === nothing && return nothing
    logx1 = log(f.x[1])
    logx2 = log(f.x[2])
    target = logx1 - logx2 + L.lnphi[1] - L.lnphi[2]

    function vapor_trial(z)
        y = _logistic_pair(z)
        vf = _with_x(f, y)
        V = _phase_at(vf, T, P, "vapor")
        V === nothing && return nothing
        residual = z + V.lnphi[1] - V.lnphi[2] - target
        return (residual=residual, y=y, V=V)
    end

    function finish(trial)
        _distinct(L, trial.V) || return nothing
        g = logx1 - log(trial.y[1]) + L.lnphi[1] - trial.V.lnphi[1]
        isfinite(g) || return nothing
        return (P=P, L=L, V=trial.V, y=trial.y, g=g,
                difference=trial.residual)
    end

    z = clamp(target, -700.0, 700.0)
    for iteration in 1:45
        trial = vapor_trial(z)
        trial === nothing && break
        abs(trial.residual) < 2.0e-10 && return finish(trial)
        nextz = clamp(z - 0.7 * clamp(trial.residual, -4.0, 4.0),
                      -700.0, 700.0)
        nextz == z && break
        z = nextz
    end

    lo = clamp(min(-40.0, target - 30.0), -700.0, 700.0)
    hi = clamp(max(40.0, target + 30.0), -700.0, 700.0)
    left = vapor_trial(lo)
    right = vapor_trial(hi)
    (left === nothing || right === nothing) && return nothing
    _signchange(left.residual, right.residual) || return nothing
    for iteration in 1:75
        z = lo + 0.5 * (hi - lo)
        trial = vapor_trial(z)
        trial === nothing && return nothing
        abs(trial.residual) < 2.0e-10 && return finish(trial)
        if _signchange(left.residual, trial.residual)
            hi = z
            right = trial
        else
            lo = z
            left = trial
        end
    end
    return nothing
end

function _refine_bubble(f, T, seed, c, cuts)
    current = seed
    for iteration in 1:35
        abs(current.g) < 2.0e-8 && return current
        logP = log(current.P)
        h = 0.002
        left = _bubble_inner(f, T, exp(logP - h), c, cuts)
        right = _bubble_inner(f, T, exp(logP + h), c, cuts)
        slope = -1.0
        if left !== nothing && right !== nothing
            candidate = (right.g - left.g) / (2.0 * h)
            if isfinite(candidate) && abs(candidate) > 1.0e-7
                slope = candidate
            end
        end
        step = clamp(-current.g / slope, -2.0, 2.0)
        accepted = false
        damping = 1.0
        for search in 1:12
            trialP = exp(logP + damping * step)
            if isfinite(trialP) && trialP > 0.0
                trial = _bubble_inner(f, T, trialP, c, cuts)
                if trial !== nothing && abs(trial.g) < abs(current.g)
                    current = trial
                    accepted = true
                    break
                end
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bracket_bubble(f, T, left, right, c, cuts)
    lo = log(left.P)
    hi = log(right.P)
    for iteration in 1:75
        mid = lo + 0.5 * (hi - lo)
        trial = _bubble_inner(f, T, exp(mid), c, cuts)
        trial === nothing && return nothing
        abs(trial.g) < 2.0e-8 && return trial
        if _signchange(left.g, trial.g)
            hi = mid
            right = trial
        else
            lo = mid
            left = trial
        end
    end
    return nothing
end

function _bubble_result(f, masses, point)
    residual = [log(f.x[i]) - log(point.y[i]) +
                point.L.lnphi[i] - point.V.lnphi[i] for i in 1:2]
    good = maximum(abs.(residual)) < 1.0e-7 && _distinct(point.L, point.V)
    good || return _failed_bubble("fugacity equality was not resolved")
    y = point.y ./ sum(point.y)
    return (P_Pa=point.P, y_vapor=y,
            rho_liquid_mol_m3=point.L.rho,
            rho_vapor_mol_m3=point.V.rho,
            rho_liquid_mass_kg_m3=point.L.rho * sum(f.x .* masses),
            rho_vapor_mass_kg_m3=point.V.rho * sum(y .* masses),
            log_fugacity_residual=residual,
            converged=true, message="ok")
end

function _pure_saturation(f, T)
    c = _check_curve(_isotherm(T, f))
    cuts = _spinodals(c)
    cuts === nothing && return nothing
    intervals = Tuple{Float64, Float64}[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        _dp_eta(c, lo + 0.5 * (hi - lo)) > 0.0 &&
            push!(intervals, (lo, hi))
    end
    length(intervals) >= 2 || return nothing
    pmin = max(0.0, _pressure_eta(c, intervals[end][1]))
    pmax = min(_pressure_eta(c, intervals[1][2]),
               _pressure_eta(c, intervals[end][2]))
    (isfinite(pmax) && pmax > pmin) || return nothing
    scale = R * T / c.b
    width = pmax - pmin
    low = pmin > 0.0 ? pmin + 1.0e-9 * width : max(1.0e-12, scale * 1.0e-18)
    high = pmax - 1.0e-9 * width
    0.0 < low < high || return nothing

    function trial(P)
        L = _phase_at(f, T, P, "liquid", c, cuts)
        V = _phase_at(f, T, P, "vapor", c, cuts)
        (L === nothing || V === nothing) && return nothing
        _distinct(L, V) || return nothing
        return (P=P, L=L, V=V, g=L.lnphi[1] - V.lnphi[1])
    end

    left = trial(low)
    right = trial(high)
    (left === nothing || right === nothing) && return nothing
    abs(left.g) < 2.0e-8 && return left
    abs(right.g) < 2.0e-8 && return right
    _signchange(left.g, right.g) || return nothing
    lo, hi = log(low), log(high)
    for iteration in 1:95
        mid = lo + 0.5 * (hi - lo)
        point = trial(exp(mid))
        point === nothing && return nothing
        abs(point.g) < 2.0e-8 && return point
        if _signchange(left.g, point.g)
            hi = mid
            right = point
        else
            lo = mid
            left = point
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from equality of component fugacities.
Returns pressure, normalized vapor composition, both molar densities, and
convergence status. Pure endpoints use a pure-fluid saturation calculation.
A solution must have distinct liquid and vapor densities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    f = _fluid(x_liquid, m, sigma_A, epsilon_K, kij)
    length(f.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    masses = _masses(molar_mass_g_mol, 2)

    if any(t -> t == 0.0, f.x)
        active = f.x[1] > 0.0 ? 1 : 2
        pure = Fluid([1.0], [f.m[active]], [f.sigma[active]],
                     [f.epsilon[active]], zeros(1, 1))
        point = _pure_saturation(pure, T)
        point === nothing &&
            return _failed_bubble("no resolved pure-endpoint saturation state")
        y = copy(f.x)
        return (P_Pa=point.P, y_vapor=y,
                rho_liquid_mol_m3=point.L.rho,
                rho_vapor_mol_m3=point.V.rho,
                rho_liquid_mass_kg_m3=point.L.rho * masses[active],
                rho_vapor_mass_kg_m3=point.V.rho * masses[active],
                log_fugacity_residual=[point.g],
                converged=true, message="ok")
    end

    c = _check_curve(_isotherm(T, f))
    cuts = _spinodals(c)
    cuts === nothing && return _failed_bubble("nonfinite pressure curve")
    scale = R * T / c.b
    isfinite(scale) || return _failed_bubble("pressure scale is nonfinite")
    psmall = max(1.0e-10, scale * 1.0e-16)
    pbig = scale * 10.0
    (isfinite(pbig) && pbig > psmall) ||
        return _failed_bubble("pressure search range is not representable")
    logsmall, logbig = log(psmall), log(pbig)
    candidates = collect(range(logsmall, logbig, length=100))

    # Estimate pressure from liquid component fugacities with an ideal vapor.
    Lsmall = _phase_at(f, T, psmall, "liquid", c, cuts)
    if Lsmall !== nothing && Lsmall.eta > 0.05
        terms = [log(f.x[i]) + logsmall + Lsmall.lnphi[i] for i in 1:2]
        top = maximum(terms)
        estimate = top + log(sum(exp(t - top) for t in terms))
        if isfinite(estimate)
            append!(candidates, [estimate + s for s in range(-3.0, 3.0, length=17)])
        end
    end

    # Extra samples cover narrow coexistence ranges near critical conditions.
    for cut in cuts[2:(end - 1)]
        pcut = _pressure_eta(c, cut)
        if isfinite(pcut) && pcut > 0.0
            append!(candidates, [log(pcut) + s
                                 for s in (-0.2, -0.05, -0.005, 0.0, 0.005, 0.05, 0.2)])
        end
    end
    if length(cuts) >= 4
        spinpressures = [_pressure_eta(c, cut) for cut in cuts[2:(end - 1)]]
        positive = filter(t -> isfinite(t) && t > 0.0, spinpressures)
        if length(positive) >= 2
            lower, upper = minimum(positive), maximum(positive)
            if upper > lower
                append!(candidates, log.(collect(range(lower, upper, length=25))))
            end
        end
    end
    filter!(t -> isfinite(t) && logsmall <= t <= logbig, candidates)
    sort!(candidates)
    unique!(candidates)

    previous = nothing
    attempts = 0
    for logP in candidates
        point = _bubble_inner(f, T, exp(logP), c, cuts)
        point === nothing && continue
        abs(point.g) < 2.0e-8 && return _bubble_result(f, masses, point)
        if previous !== nothing && _signchange(previous.g, point.g)
            answer = _bracket_bubble(f, T, previous, point, c, cuts)
            answer !== nothing && return _bubble_result(f, masses, answer)
        end
        if attempts < 8 || abs(point.g) < 2.0
            attempts += 1
            answer = _refine_bubble(f, T, point, c, cuts)
            answer !== nothing && return _bubble_result(f, masses, answer)
        end
        previous = point
    end
    return _failed_bubble("no distinct bubble state resolved in the pressure search")
end

end