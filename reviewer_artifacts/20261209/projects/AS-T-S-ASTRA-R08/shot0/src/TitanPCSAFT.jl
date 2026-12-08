module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(values, n, label; positive=false)
    values isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    length(values) == n || throw(DimensionMismatch("$label must have length $n"))
    all(v -> v isa Real, values) || throw(ArgumentError("$label must contain real numbers"))
    result = Float64.(collect(values))
    all(isfinite, result) || throw(ArgumentError("$label contains nonfinite values"))
    if positive
        all(v -> v > 0, result) || throw(ArgumentError("$label must be positive"))
    end
    return result
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    composition = _vector(x, n, "x")
    all(v -> v >= 0, composition) || throw(ArgumentError("negative mole fraction"))
    total = sum(composition)
    total > 0 && abs(total - 1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total
    mm = _vector(m, n, "m"; positive=true)
    ss = _vector(sigma, n, "sigma_A"; positive=true)
    ee = _vector(epsilon, n, "epsilon_K"; positive=true)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be $n by $n"))
    all(v -> v isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) || throw(ArgumentError("kij contains nonfinite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 || throw(ArgumentError("kij diagonal must be zero"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    return t, composition, Parameters(mm, ss, ee, kk)
end

# This internal function deliberately does not normalize x. Independent
# composition derivatives in A.33 hold number density and other x_j fixed.
# Complex inputs propagate analytically for complex-step differentiation.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    ai = [c[1] + f1 * c[2] + f2 * c[3] for c in A_COEFF]
    bi = [c[1] + f1 * c[2] + f2 * c[3] for c in B_COEFF]
    dispersion1 = zero(s0 + T)
    dispersion2 = zero(s0 + T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        dispersion1 += weight * eij
        dispersion2 += weight * eij^2
    end
    rho_per_eta = 6 / (pi * s3 * NUMBER_DENSITY_FACTOR)
    return (
        T=T, x=x, m=p.m, d=d, mbar=s0, s3=s3,
        z2_per_eta=s2 / s3,
        r12=s1 * s2 / (s0 * s3),
        r23=s2^3 / (s0 * s3^2),
        ai=ai, bi=bi, dispersion1=dispersion1, dispersion2=dispersion2,
        rho_per_eta=rho_per_eta, Pscale=R * T * rho_per_eta
    )
end

# Returns dimensionless residual Helmholtz energy and TOTAL Z.
# Moment ratios remove the apparent zero-density singularities in A.6.
function _eos(q, eta)
    u = 1 - eta
    z2 = eta * q.z2_per_eta
    ahs = 3 * eta * q.r12 / u + eta * q.r23 / u^2 +
          (q.r23 - 1) * log1p(-eta)
    zhs = eta / u + 3 * eta * q.r12 / u^2 +
          eta^2 * (3 - eta) * q.r23 / u^3
    ahc = q.mbar * ahs
    zhc = q.mbar * zhs
    for i in eachindex(q.x)
        h = q.d[i] / 2
        gm1 = eta / u + h * 3 * z2 / u^2 + h^2 * 2 * z2^2 / u^3
        g = 1 + gm1
        rhodg = eta / u^2 +
                h * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
                h^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        weight = q.x[i] * (q.m[i] - 1)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rhodg / g
    end

    c1 = 1 / (1 + q.mbar * (8 * eta - 2 * eta^2) / u^4 +
              (1 - q.mbar) * (20 * eta - 27 * eta^2 +
               12 * eta^3 - 2 * eta^4) / (u^2 * (2 - eta)^2))
    c2 = -c1^2 * (
        q.mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - q.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u^3 * (2 - eta)^3)
    )

    i1 = q.ai[7]
    i2 = q.bi[7]
    di1 = 7 * q.ai[7]
    di2 = 7 * q.bi[7]
    for j in 6:-1:1
        i1 = i1 * eta + q.ai[j]
        i2 = i2 * eta + q.bi[j]
        di1 = di1 * eta + j * q.ai[j]
        di2 = di2 * eta + j * q.bi[j]
    end

    rho_number = eta * 6 / (pi * q.s3)
    adisp = -2 * pi * rho_number * i1 * q.dispersion1 -
            pi * rho_number * q.mbar * c1 * i2 * q.dispersion2
    zdisp = -2 * pi * rho_number * di1 * q.dispersion1 -
            pi * rho_number * q.mbar *
            (c1 * di2 + c2 * eta * i2) * q.dispersion2
    return ahc + adisp, 1 + zhc + zdisp
end

_pressure(q, eta) = q.Pscale * eta * _eos(q, eta)[2]
_slope(q, eta) = imag(_pressure(q, complex(eta, 1e-20))) / 1e-20

function _bisect_zero(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0 && return lo
    fhi == 0 && return hi
    signbit(flo) != signbit(fhi) || error("internal unbracketed root")
    for iteration in 1:100
        mid = (lo + hi) / 2
        fm = f(mid)
        isfinite(fm) || error("nonfinite function during root isolation")
        if fm == 0 || hi - lo <= 2e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# Locate spinodals first, then isolate roots on increasing-pressure intervals.
# Log spacing resolves the dilute branch; linear spacing resolves dense loops.
function _branches(q)
    grid = vcat(
        [0.0],
        exp.(range(log(1e-12), log(0.02); length=120)),
        collect(range(0.02, ETA_MAX; length=769))
    )
    boundaries = Float64[0.0]
    previous_eta = grid[1]
    previous_slope = _slope(q, previous_eta)
    for eta in grid[2:end]
        slope = _slope(q, eta)
        isfinite(slope) || error("nonfinite EOS derivative while locating density branches")
        if slope == 0
            if eta - boundaries[end] > 1e-12
                push!(boundaries, eta)
            end
        elseif previous_slope != 0 && signbit(slope) != signbit(previous_slope)
            root = _bisect_zero(e -> _slope(q, e), previous_eta, eta)
            if root - boundaries[end] > 1e-12
                push!(boundaries, root)
            end
        end
        previous_eta, previous_slope = eta, slope
    end
    push!(boundaries, ETA_MAX)
    result = Tuple{Float64,Float64}[]
    for i in 1:(length(boundaries) - 1)
        lo, hi = boundaries[i], boundaries[i + 1]
        if _slope(q, (lo + hi) / 2) > 0
            push!(result, (lo, hi))
        end
    end
    return result
end

function _root_on_branch(q, P, branch)
    lo, hi = branch
    plow, phigh = _pressure(q, lo), _pressure(q, hi)
    if !isfinite(plow) || !isfinite(phigh) || P < plow || P > phigh
        return nothing
    end
    best = (lo + hi) / 2
    best_error = Inf
    for iteration in 1:160
        mid = (lo + hi) / 2
        residual = _pressure(q, mid) - P
        isfinite(residual) || return nothing
        if abs(residual) < best_error
            best, best_error = mid, abs(residual)
        end
        if abs(residual) <= max(1e-8, P * 2e-12)
            return mid
        end
        if residual > 0
            hi = mid
        else
            lo = mid
        end
        if hi - lo <= 4 * eps(Float64) * max(abs(mid), 1e-100)
            break
        end
    end
    return best_error <= max(2e-6, P * 2e-9) ? best : nothing
end

function _roots(q, P, branches)
    result = Float64[]
    for branch in branches
        root = _root_on_branch(q, P, branch)
        if root !== nothing && root > 0
            if isempty(result) || abs(root - result[end]) > 1e-11
                push!(result, root)
            end
        end
    end
    return result
end

function _select_root(q, P, phase, branches)
    roots = _roots(q, P, branches)
    isempty(roots) && return nothing
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]
    energies = map(roots) do eta
        a, z = _eos(q, eta)
        z > 0 ? a + z - 1 - log(z) : Inf
    end
    return roots[argmin(energies)]
end

function _fugacity(T, rho, x, p; q=_prepare(T, x, p))
    a, z = _eos(q, rho / q.rho_per_eta)
    isfinite(a) && isfinite(z) && z > 0 ||
        throw(DomainError(z, "fugacity requires a finite positive Z"))
    derivatives = zeros(length(x))
    step = 1e-20
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, step)
        qc = _prepare(T, xc, p)
        derivatives[i] = imag(_eos(qc, rho / qc.rho_per_eta)[1]) / step
    end
    average = sum(x .* derivatives)
    mu = [a + (z - 1) + derivative - average for derivative in derivatives]
    lnphi = mu .- log(z)
    all(isfinite, lnphi) || error("nonfinite fugacity coefficient")
    return (a=a, Z=z, mu=mu, lnphi=lnphi)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at specified molar density. Density may be zero
(the exact dilute limit). Negative pressures on metastable/unstable portions
of an isotherm are returned as EOS values, without assigning phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 || throw(ArgumentError("density must be finite and nonnegative"))
    q = _prepare(T, xx, p)
    eta = rho / q.rho_per_eta
    0 <= eta <= ETA_MAX || throw(DomainError(eta, "packing fraction outside [0, $ETA_MAX]"))
    a, z = _eos(q, eta)
    pressure = R * T * rho * z
    all(isfinite, (a, z, pressure)) || error("nonfinite EOS result")
    return (P_Pa=pressure, Z=z, Ares_J_mol=R * T * a,
            eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Find a homogeneous density root. Phase is "vapor", "liquid", or "stable".
Stable selects minimum Gibbs energy among mechanically stable homogeneous
roots at the specified composition; it does not perform a mixture flash.

Sres_J_mol_K uses the fixed-temperature, fixed-density ideal-gas reference
of the supplied public table. Sres_PT_J_mol_K additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mass = _vector(molar_mass_g_mol, length(xx), "molar_mass_g_mol"; positive=true)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    q = _prepare(T, xx, p)
    branches = _branches(q)
    eta = _select_root(q, P, ph, branches)
    eta === nothing && error("no converged mechanically stable density root in the physical packing interval")
    rho = eta * q.rho_per_eta
    f = _fugacity(T, rho, xx, p; q=q)

    # A.46 requires derivative of reduced a at FIXED number density.
    step = 1e-20 * max(T, 1.0)
    qt = _prepare(complex(T, step), xx, p)
    aT = imag(_eos(qt, rho / qt.rho_per_eta)[1]) / step
    Ares = R * T * f.a
    Hres = R * T * (-T * aT + f.Z - 1)
    Srho = -R * (f.a + T * aT)
    Spt = Srho + R * log(f.Z)
    Gres = R * T * (f.a + f.Z - 1 - log(f.Z))
    pressure_calculated = R * T * rho * f.Z
    all(isfinite, (rho, Ares, Hres, Srho, Spt, Gres)) ||
        error("nonfinite thermodynamic state")
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* mass) * 1e-3,
        Z=f.Z, Ares_J_mol=Ares, Hres_J_mol=Hres,
        Sres_J_mol_K=Srho, Sres_PT_J_mol_K=Spt,
        Gres_J_mol=Gres, lnphi=f.lnphi, mu_res_over_RT=f.mu,
        eta=eta, P_calculated_Pa=pressure_calculated,
        pressure_residual_Pa=pressure_calculated - P,
        phase=ph, converged=true
    )
end

# Numerically stable binary composition from log(y1/y2).
function _composition(u)
    if u >= 0
        v = exp(-u)
        return [1 / (1 + v), v / (1 + v)]
    else
        v = exp(u)
        return [v / (1 + v), 1 / (1 + v)]
    end
end

function _logsumexp(a, b)
    top = max(a, b)
    return top + log(exp(a - top) + exp(b - top))
end

# Solve vapor composition at fixed pressure. The liquid composition and its
# isotherm branches are fixed throughout the outer pressure calculation.
function _bubble_trial(T, P, x, p, ql, liquid_branches, seed)
    etal = _select_root(ql, P, "liquid", liquid_branches)
    etal === nothing && return nothing
    rhol = etal * ql.rho_per_eta
    fl = _fugacity(T, rhol, x, p; q=ql)

    if x[1] == 0 || x[2] == 0
        roots = _roots(ql, P, liquid_branches)
        length(roots) >= 2 || return nothing
        rhov = roots[1] * ql.rho_per_eta
        rhol > rhov * (1 + 1e-6) || return nothing
        fv = _fugacity(T, rhov, x, p; q=ql)
        active = x[1] > 0 ? 1 : 2
        return (P=P, y=copy(x), rhol=rhol, rhov=rhov,
                residual=fl.lnphi[active] - fv.lnphi[active])
    end

    lx1, lx2 = log(x[1]), log(x[2])
    ideal_u = lx1 - lx2 + fl.lnphi[1] - fl.lnphi[2]
    initial_u = seed === nothing ? ideal_u : log(seed[1]) - log(seed[2])
    starts = unique([initial_u, ideal_u, ideal_u + 3, ideal_u - 3])
    for initial in starts
        u = clamp(initial, -700.0, 700.0)
        previous_u = NaN
        previous_f = NaN
        for iteration in 1:70
            y = _composition(u)
            qv = _prepare(T, y, p)
            vapor_branches = _branches(qv)
            etav = _select_root(qv, P, "vapor", vapor_branches)
            etav === nothing && break
            rhov = etav * qv.rho_per_eta
            fv = _fugacity(T, rhov, y, p; q=qv)
            w1 = lx1 + fl.lnphi[1] - fv.lnphi[1]
            w2 = lx2 + fl.lnphi[2] - fv.lnphi[2]
            residual_u = u - (w1 - w2)
            isfinite(residual_u) || break
            if abs(residual_u) < 2e-10
                # Reject the trivial one-phase solution y=x, rhoV=rhoL.
                if rhol > rhov * (1 + 1e-6)
                    return (P=P, y=y, rhol=rhol, rhov=rhov,
                            residual=_logsumexp(w1, w2))
                end
                break
            end
            update = 0.7 * residual_u
            if isfinite(previous_f) && abs(u - previous_u) > 1e-10
                derivative = (residual_u - previous_f) / (u - previous_u)
                if isfinite(derivative) && derivative > 0.05
                    update = residual_u / derivative
                end
            end
            previous_u, previous_f = u, residual_u
            u = clamp(u - clamp(update, -3.0, 3.0), -700.0, 700.0)
        end
    end
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

function _bubble_result(trial, iterations)
    return (
        P_Pa=trial.P, y_vapor=trial.y ./ sum(trial.y),
        rho_liquid_mol_m3=trial.rhol,
        rho_vapor_mol_m3=trial.rhov,
        fugacity_log_residual=abs(trial.residual),
        iterations=iterations, converged=true
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Isothermal binary bubble point. Solves equality of component fugacities,
normalizes the vapor composition, and rejects coincident density solutions.
Pure endpoints are supported. A failed search returns converged=false and NaNs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _vector(molar_mass_g_mol, 2, "molar_mass_g_mol"; positive=true)
    ql = _prepare(T, x, p)
    branches = _branches(ql)
    isempty(branches) && return _bubble_failure("no mechanically stable liquid branch")
    lower_liquid_pressure = max(0.0, _pressure(ql, branches[end][1]))
    upper_pressure = _pressure(ql, branches[end][2])
    upper_pressure > 0 || return _bubble_failure("no positive-pressure liquid branch")

    floor_pressure = max(1e-100, ql.Pscale * 1e-60,
                         lower_liquid_pressure * (1 + 1e-10))
    P = max(floor_pressure, ql.Pscale * 1e-10)
    P < upper_pressure || return _bubble_failure("empty bubble pressure search interval")
    positive_trial = nothing
    negative_trial = nothing
    invalid_upper = nothing
    seed = nothing

    for iteration in 1:160
        trial = _bubble_trial(T, P, x, p, ql, branches, seed)
        if trial !== nothing
            seed = trial.y
            if abs(trial.residual) <= 3e-9
                return _bubble_result(trial, iteration)
            elseif trial.residual > 0
                if positive_trial === nothing || P > positive_trial.P
                    positive_trial = trial
                end
            else
                if negative_trial === nothing || P < negative_trial.P
                    negative_trial = trial
                end
            end
        elseif positive_trial !== nothing && P > positive_trial.P
            invalid_upper = invalid_upper === nothing ? P : min(P, invalid_upper)
        end

        next_pressure = P
        if positive_trial !== nothing && negative_trial !== nothing
            if positive_trial.P >= negative_trial.P
                return _bubble_failure("bubble residual did not form an ordered pressure bracket")
            end
            next_pressure = sqrt(positive_trial.P * negative_trial.P)
            seed = positive_trial.y
        elseif positive_trial !== nothing && invalid_upper !== nothing
            next_pressure = sqrt(positive_trial.P * invalid_upper)
            seed = positive_trial.y
        elseif positive_trial !== nothing
            factor = exp(clamp(positive_trial.residual, log(1.15), log(4.0)))
            next_pressure = min(positive_trial.P * factor, upper_pressure * (1 - 1e-10))
            seed = positive_trial.y
        elseif negative_trial !== nothing
            next_pressure = max(floor_pressure, P / 3)
        else
            next_pressure = min(P * 1.8, upper_pressure * (1 - 1e-10))
        end

        if !isfinite(next_pressure) || next_pressure <= 0 ||
           abs(log(next_pressure / P)) < 2e-13
            return _bubble_failure("no separated vapor-liquid bubble root resolved")
        end
        P = next_pressure
    end
    return _bubble_failure("bubble-point iteration limit reached")
end

end