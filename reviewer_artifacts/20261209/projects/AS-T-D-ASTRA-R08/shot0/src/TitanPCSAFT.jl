module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1.
# Each row contains the three chain-length coefficients for one power of eta.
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

# A scalar forward-mode derivative. Only elementary operations needed by the
# Helmholtz model are implemented. No external differentiation package is used.
struct _Dual <: Number
    v::Float64
    d::Float64
end

Base.:+(a::_Dual, b::_Dual) = _Dual(a.v + b.v, a.d + b.d)
Base.:+(a::_Dual, b::Real) = _Dual(a.v + b, a.d)
Base.:+(a::Real, b::_Dual) = b + a

Base.:-(a::_Dual) = _Dual(-a.v, -a.d)
Base.:-(a::_Dual, b::_Dual) = _Dual(a.v - b.v, a.d - b.d)
Base.:-(a::_Dual, b::Real) = _Dual(a.v - b, a.d)
Base.:-(a::Real, b::_Dual) = _Dual(a - b.v, -b.d)

Base.:*(a::_Dual, b::_Dual) = _Dual(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_Dual, b::Real) = _Dual(a.v * b, a.d * b)
Base.:*(a::Real, b::_Dual) = b * a

function Base.:/(a::_Dual, b::_Dual)
    v = a.v / b.v
    return _Dual(v, (a.d - v * b.d) / b.v)
end

Base.:/(a::_Dual, b::Real) = _Dual(a.v / b, a.d / b)

function Base.:/(a::Real, b::_Dual)
    v = a / b.v
    return _Dual(v, -v * b.d / b.v)
end

function Base.:^(a::_Dual, k::Integer)
    k == 0 && return _Dual(1.0, 0.0)
    k == 1 && return a
    return _Dual(a.v^k, k * a.v^(k - 1) * a.d)
end

function Base.exp(a::_Dual)
    v = exp(a.v)
    return _Dual(v, v * a.d)
end

Base.log(a::_Dual) = _Dual(log(a.v), a.d / a.v)
Base.log1p(a::_Dual) = _Dual(log1p(a.v), a.d / (1.0 + a.v))

function Base.sqrt(a::_Dual)
    v = sqrt(a.v)
    return _Dual(v, a.d / (2.0 * v))
end

_value(a::Real) = Float64(a)
_value(a::_Dual) = a.v

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _finite_real(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    converted = Float64(value)
    isfinite(converted) || throw(ArgumentError("$label must be finite"))
    return converted
end

function _positive(value, label)
    converted = _finite_real(value, label)
    converted > 0.0 || throw(ArgumentError("$label must be positive"))
    return converted
end

function _vector(values, label)
    values isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    return [_finite_real(value, label) for value in values]
end

function _prepare(x_input, m_input, sigma_input, epsilon_input, kij_input)
    x = _vector(x_input, "composition")
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    m = _vector(m_input, "segment numbers")
    sigma = _vector(sigma_input, "segment diameters")
    epsilon = _vector(epsilon_input, "segment energies")

    length(m) == n && length(sigma) == n && length(epsilon) == n ||
        throw(ArgumentError("component parameter vectors must match composition length"))

    all(v -> v > 0.0, m) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sigma) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, epsilon) ||
        throw(ArgumentError("epsilon/k values must be positive"))
    all(v -> v >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(x)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    x ./= sx

    kij_input isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij_input) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))

    kij = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        kij[i, j] = _finite_real(kij_input[i, j], "kij")
    end
    for i in 1:n
        abs(kij[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kij[i, i] = 0.0
    end
    for i in 1:n, j in (i + 1):n
        scale = max(1.0, abs(kij[i, j]), abs(kij[j, i]))
        abs(kij[i, j] - kij[j, i]) <= 1.0e-12 * scale ||
            throw(ArgumentError("kij must be symmetric"))
        average = 0.5 * (kij[i, j] + kij[j, i])
        kij[i, j] = average
        kij[j, i] = average
    end

    return x, _Model(m, sigma, epsilon, kij)
end

function _masses(mass_input, n)
    mass = _vector(mass_input, "molar masses")
    length(mass) == n ||
        throw(ArgumentError("molar mass vector must match the component count"))
    all(v -> v > 0.0, mass) ||
        throw(ArgumentError("molar masses must be positive"))
    return mass
end

function _phase_name(phase)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    name = lowercase(String(phase))
    name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return name
end

# Temperature/composition-dependent quantities. The composition is deliberately
# not normalized here: Appendix A composition derivatives are unconstrained,
# at fixed temperature and molecular number density.
function _context(T, x, model::_Model)
    ncomp = length(x)
    d = [
        model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:ncomp
    ]

    mbar = 0.0
    for i in 1:ncomp
        mbar = mbar + x[i] * model.m[i]
    end

    q = ntuple(4) do j
        value = 0.0
        for i in 1:ncomp
            value = value + x[i] * model.m[i] * d[i]^(j - 1)
        end
        value
    end

    q0, q1, q2, q3 = q
    if !isfinite(_value(q3)) || _value(q3) <= 0.0
        throw(DomainError(_value(q3), "invalid segment-volume moment"))
    end

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = ntuple(j -> A_COEFF[j][1] + f1 * A_COEFF[j][2] +
                    f2 * A_COEFF[j][3], 7)
    b = ntuple(j -> B_COEFF[j][1] + f1 * B_COEFF[j][2] +
                    f2 * B_COEFF[j][3], 7)

    S1 = 0.0
    S2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (model.sigma[i] + model.sigma[j])
        epsilonij = sqrt(model.epsilon[i] * model.epsilon[j]) *
                    (1.0 - model.kij[i, j])
        energy = epsilonij / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        S1 = S1 + weight * energy
        S2 = S2 + weight * energy^2
    end

    weights = [x[i] * (model.m[i] - 1.0) for i in 1:ncomp]
    moment_A = q1 * q2 / (q0 * q3)
    moment_B = q2^3 / (q0 * q3^2)

    return (
        d = d,
        weights = weights,
        mbar = mbar,
        q2_over_q3 = q2 / q3,
        eta_factor = (pi / 6.0) * q3,
        moment_A = moment_A,
        moment_B = moment_B,
        a = a,
        b = b,
        S1 = S1,
        S2 = S2
    )
end

# n is molecular number density in angstrom^-3.
# Returns dimensionless residual Helmholtz energy and TOTAL compressibility.
# The moment-ratio form is algebraically equivalent to Appendix A.6, including
# at n -> 0, without dividing by density moments that vanish in that limit.
function _core(n, c)
    eta = n * c.eta_factor
    w = 1.0 - eta
    zeta2 = eta * c.q2_over_q3

    ahs = 3.0 * eta * c.moment_A / w +
          eta * c.moment_B / w^2 +
          (c.moment_B - 1.0) * log1p(-eta)

    Zhs = eta / w +
          3.0 * eta * c.moment_A / w^2 +
          eta^2 * c.moment_B * (3.0 - eta) / w^3

    ahc = c.mbar * ahs
    Zhc = c.mbar * Zhs
    for i in eachindex(c.d)
        t = 0.5 * c.d[i]
        gminus1 = eta / w +
                  3.0 * t * zeta2 / w^2 +
                  2.0 * t^2 * zeta2^2 / w^3
        g = 1.0 + gminus1
        rho_dg = eta / w^2 +
                 t * (3.0 * zeta2 / w^2 +
                      6.0 * zeta2 * eta / w^3) +
                 t^2 * (4.0 * zeta2^2 / w^3 +
                        6.0 * zeta2^2 * eta / w^4)
        ahc = ahc - c.weights[i] * log1p(gminus1)
        Zhc = Zhc - c.weights[i] * rho_dg / g
    end

    Aeta = (8.0 * eta - 2.0 * eta^2) / w^4
    Beta = (20.0 * eta - 27.0 * eta^2 +
            12.0 * eta^3 - 2.0 * eta^4) / (w^2 * (2.0 - eta)^2)

    C1 = 1.0 / (1.0 + c.mbar * Aeta + (1.0 - c.mbar) * Beta)
    C2 = -C1^2 * (
        c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / w^5 +
        (1.0 - c.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (w^3 * (2.0 - eta)^3)
    )

    I1 = 0.0
    I2 = 0.0
    J1 = 0.0
    J2 = 0.0
    for j in 7:-1:1
        I1 = I1 * eta + c.a[j]
        I2 = I2 * eta + c.b[j]
        # J = derivative of eta*I with respect to eta.
        J1 = J1 * eta + j * c.a[j]
        J2 = J2 * eta + j * c.b[j]
    end

    adisp = -2.0 * pi * n * I1 * c.S1 -
            pi * n * c.mbar * C1 * I2 * c.S2
    Zdisp = -2.0 * pi * n * J1 * c.S1 -
            pi * n * c.mbar * (C1 * J2 + C2 * eta * I2) * c.S2

    return (a = ahc + adisp, Z = 1.0 + Zhc + Zdisp, eta = eta)
end

function _chemical(n, T, x, model, c = _context(T, x, model))
    base = _core(n, c)
    if length(x) == 1
        mu = [base.a + base.Z - 1.0]
    else
        ax = Vector{Float64}(undef, length(x))
        for k in eachindex(x)
            xd = [_Dual(x[i], i == k ? 1.0 : 0.0) for i in eachindex(x)]
            differentiated = _core(n, _context(T, xd, model))
            ax[k] = differentiated.a.d
        end
        weighted = sum(x .* ax)
        mu = [base.a + base.Z - 1.0 + ax[k] - weighted for k in eachindex(x)]
    end
    return (a = base.a, Z = base.Z, eta = base.eta, mu = mu)
end

function _eta_eval(eta, T, c)
    nd = _Dual(eta / c.eta_factor, 1.0 / c.eta_factor)
    values = _core(nd, c)
    pressure = (R * T / NUMBER_DENSITY_FACTOR) * nd * values.Z
    return (
        eta = eta,
        p = pressure.v,
        dp = pressure.d,
        a = values.a.v,
        Z = values.Z.v
    )
end

function _spinodal(lo, hi, T, c)
    dlo = _eta_eval(lo, T, c).dp
    for iteration in 1:80
        mid = 0.5 * (lo + hi)
        dm = _eta_eval(mid, T, c).dp
        if !isfinite(dm)
            return mid
        end
        if dm == 0.0 || hi - lo <= 2.0e-13 * max(abs(mid), 1.0e-8)
            return mid
        end
        if signbit(dlo) == signbit(dm)
            lo = mid
            dlo = dm
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

function _collect_bracket!(brackets, exact, lo, hi, flo, fhi)
    isfinite(flo) && isfinite(fhi) || return
    flo == 0.0 && lo > 0.0 && push!(exact, lo)
    fhi == 0.0 && hi > 0.0 && push!(exact, hi)
    if flo != 0.0 && fhi != 0.0 && signbit(flo) != signbit(fhi)
        push!(brackets, (lo, hi))
    end
    return
end

function _root_tolerance(P, eta, T, c)
    ideal_scale = R * T * eta / c.eta_factor / NUMBER_DENSITY_FACTOR
    return max(5.0e-12 * P, 64.0 * eps(Float64) * max(P, ideal_scale))
end

function _refine_pressure(lo, hi, T, P, c)
    flo = _eta_eval(lo, T, c).p - P
    fhi = _eta_eval(hi, T, c).p - P
    flo == 0.0 && return lo
    fhi == 0.0 && return hi

    ideal_eta = P / (R * T) * NUMBER_DENSITY_FACTOR * c.eta_factor
    current = lo < ideal_eta < hi ? ideal_eta : 0.5 * (lo + hi)
    best = current
    best_error = Inf

    for iteration in 1:120
        value = _eta_eval(current, T, c)
        f = value.p - P
        if !isfinite(f)
            current = 0.5 * (lo + hi)
            continue
        end
        if abs(f) < best_error
            best_error = abs(f)
            best = current
        end
        if abs(f) <= _root_tolerance(P, current, T, c)
            return current
        end

        if signbit(f) == signbit(flo)
            lo = current
            flo = f
        else
            hi = current
            fhi = f
        end

        candidate = current - f / value.dp
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = 0.5 * (lo + hi)
        end
        if candidate == current || candidate == lo || candidate == hi
            return best
        end
        current = candidate
    end
    return best
end

# Enumerate positive, mechanically stable pressure roots. Combining a logarithmic
# dilute grid, a dense grid, and located spinodals improves branch detection.
function _density_roots(T, P, x, model, c = _context(T, x, model))
    grid = Float64[0.0, ETA_MAX]
    append!(grid, exp.(range(log(1.0e-16), log(0.08); length = 96)))
    append!(grid, range(0.0, ETA_MAX; length = 513))

    ideal_eta = P / (R * T) * NUMBER_DENSITY_FACTOR * c.eta_factor
    for factor in (0.1, 0.5, 1.0, 2.0, 10.0)
        value = factor * ideal_eta
        if isfinite(value) && 0.0 < value < ETA_MAX
            push!(grid, value)
        end
    end
    sort!(unique!(grid))

    sampled = [_eta_eval(eta, T, c) for eta in grid]
    brackets = Tuple{Float64, Float64}[]
    candidates = Float64[]
    spinodals = Float64[]

    for i in 1:(length(grid) - 1)
        left = sampled[i]
        right = sampled[i + 1]
        _collect_bracket!(
            brackets, candidates, grid[i], grid[i + 1],
            left.p - P, right.p - P
        )
        if isfinite(left.dp) && isfinite(right.dp)
            left.dp == 0.0 && push!(spinodals, grid[i])
            if left.dp != 0.0 && right.dp != 0.0 &&
               signbit(left.dp) != signbit(right.dp)
                push!(spinodals, _spinodal(grid[i], grid[i + 1], T, c))
            end
        end
    end

    edges = sort!(unique!(vcat([0.0], spinodals, [ETA_MAX])))
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        flo = _eta_eval(lo, T, c).p - P
        fhi = _eta_eval(hi, T, c).p - P
        _collect_bracket!(brackets, candidates, lo, hi, flo, fhi)
    end

    for (lo, hi) in brackets
        push!(candidates, _refine_pressure(lo, hi, T, P, c))
    end
    sort!(candidates)

    roots = NamedTuple[]
    for eta in candidates
        0.0 < eta < ETA_MAX || continue
        value = _eta_eval(eta, T, c)
        all(isfinite, (value.p, value.dp, value.a, value.Z)) || continue
        value.dp > 0.0 && value.Z > 0.0 || continue
        rho = eta / c.eta_factor / NUMBER_DENSITY_FACTOR
        pressure_tolerance = max(
            2.0e-8 * P,
            256.0 * eps(Float64) * max(P, R * T * rho)
        )
        abs(value.p - P) <= pressure_tolerance || continue
        if any(root -> abs(root.eta - eta) <=
                       5.0e-9 * max(eta, root.eta, 1.0e-30), roots)
            continue
        end
        g = value.a + value.Z - 1.0 - log(value.Z)
        push!(roots, (
            eta = eta,
            rho = rho,
            Z = value.Z,
            a = value.a,
            g = g,
            p = value.p,
            dp = value.dp
        ))
    end
    sort!(roots; by = root -> root.eta)
    return roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT pressure and residual molar Helmholtz
energy at a specified molar density. A zero density returns the ideal dilute
limit. Negative calculated pressure is retained as an EOS result; this routine
does not select or certify a stable phase.
"""
function evaluate_pressure(T_K, rho_mol_m3, x_input, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _finite_real(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("molar density must be nonnegative"))
    x, model = _prepare(x_input, m, sigma_A, epsilon_K, kij)
    c = _context(T, x, model)
    n = rho * NUMBER_DENSITY_FACTOR
    eta = n * c.eta_factor
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical search domain"))

    result = _core(n, c)
    P = rho * R * T * result.Z
    Ares = R * T * result.a
    all(isfinite, (P, result.Z, Ares)) ||
        throw(ErrorException("nonfinite fixed-density PC-SAFT result"))

    return (
        P_Pa = P,
        Z = result.Z,
        Ares_J_mol = Ares,
        eta = eta,
        converged = true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous PC-SAFT state. `phase` is "vapor", "liquid", or "stable".
The stable option minimizes Gibbs energy among mechanically stable homogeneous
density roots at the supplied composition; it is not a mixture flash.

`Sres_J_mol_K` uses an ideal gas at the same temperature and density, matching
the supplied public reference table. `Sres_PT_J_mol_K` instead uses an ideal gas
at the same temperature and pressure, as in Gross-Sadowski Appendix A.48.
"""
function evaluate_state(
    T_K, P_Pa, x_input, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    phase_name = _phase_name(phase)
    x, model = _prepare(x_input, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(x))
    c = _context(T, x, model)
    roots = _density_roots(T, P, x, model, c)
    isempty(roots) &&
        throw(ErrorException("no converged mechanically stable density root was found"))

    selected = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    else
        roots[argmin([root.g for root in roots])]
    end

    rho = selected.rho
    n = rho * NUMBER_DENSITY_FACTOR
    properties = _chemical(n, T, x, model, c)
    differentiated = _core(n, _context(_Dual(T, 1.0), x, model))
    aT = differentiated.a.d
    a = properties.a
    Z = properties.Z
    Z > 0.0 || throw(ErrorException("nonpositive compressibility at the selected root"))

    Ares = R * T * a
    Hres = R * T * (-T * aT + Z - 1.0)
    Sres = -R * (a + T * aT)
    Sres_PT = Sres + R * log(Z)
    Gres = R * T * (a + Z - 1.0 - log(Z))
    lnphi = properties.mu .- log(Z)
    Peos = rho * R * T * Z
    rho_mass = rho * sum(x .* mass) * 1.0e-3

    all(isfinite, (rho, Z, Ares, Hres, Sres, Sres_PT, Gres, Peos, rho_mass)) &&
        all(isfinite, lnphi) ||
        throw(ErrorException("nonfinite homogeneous-state property"))

    closure_tolerance = max(
        3.0e-8 * P,
        512.0 * eps(Float64) * max(P, R * T * rho)
    )
    abs(Peos - P) <= closure_tolerance ||
        throw(ErrorException("selected density failed the final pressure-closure check"))

    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho_mass,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        Sres_PT_J_mol_K = Sres_PT,
        Gres_J_mol = Gres,
        lnphi = lnphi,
        mu_res_RT = properties.mu,
        eta = properties.eta,
        P_Pa = P,
        P_eos_Pa = Peos,
        pressure_residual_Pa = Peos - P,
        phase = phase_name,
        density_root_count = length(roots),
        converged = true
    )
end

# Preserve both tiny and large mole fractions without computing the small
# fraction by subtracting a rounded large fraction from one.
function _logistic_pair(t)
    if t >= 0.0
        u = exp(-t)
        return [1.0 / (1.0 + u), u / (1.0 + u)]
    else
        u = exp(t)
        return [u / (1.0 + u), 1.0 / (1.0 + u)]
    end
end

# Coexistence variables are log(eta_liquid), log(eta_vapor), and, for a binary,
# log(y1/y2). Chemical-potential equality is written at fixed density:
# log(n_L*x_i) + mu_i^res(L) = log(n_V*y_i) + mu_i^res(V).
# It therefore does not require pressure inversion within each Newton step.
function _coexist_data(q, T, x, model, cL)
    length(q) == (length(x) == 1 ? 2 : 3) || return nothing
    all(isfinite, q) || return nothing

    logmax = log(ETA_MAX)
    -700.0 < q[1] < logmax || return nothing
    -700.0 < q[2] < logmax || return nothing
    etaL = exp(q[1])
    etaV = exp(q[2])
    etaL > etaV * (1.0 + 1.0e-7) || return nothing

    y = if length(x) == 1
        [1.0]
    else
        abs(q[3]) < 700.0 || return nothing
        _logistic_pair(q[3])
    end

    cV = _context(T, y, model)
    nL = etaL / cL.eta_factor
    nV = etaV / cV.eta_factor
    nL > 0.0 && nV > 0.0 || return nothing
    all(isfinite, (nL, nV)) || return nothing

    liquid = _chemical(nL, T, x, model, cL)
    vapor = _chemical(nV, T, y, model, cV)
    all(isfinite, liquid.mu) && all(isfinite, vapor.mu) || return nothing
    all(isfinite, (liquid.Z, vapor.Z, liquid.a, vapor.a)) || return nothing

    logratio = log(nL) - log(nV)
    scale_ratio = exp(0.5 * logratio)
    rpressure = scale_ratio * liquid.Z - vapor.Z / scale_ratio
    residual = Vector{Float64}(undef, length(x) + 1)
    residual[1] = rpressure
    for i in eachindex(x)
        residual[i + 1] = logratio + log(x[i]) - log(y[i]) +
                          liquid.mu[i] - vapor.mu[i]
    end

    PL = (R * T / NUMBER_DENSITY_FACTOR) * nL * liquid.Z
    PV = (R * T / NUMBER_DENSITY_FACTOR) * nV * vapor.Z
    all(isfinite, residual) && isfinite(PL) && isfinite(PV) || return nothing

    return (
        r = residual,
        etaL = etaL,
        etaV = etaV,
        nL = nL,
        nV = nV,
        y = y,
        PL = PL,
        PV = PV,
        cV = cV
    )
end

function _coexist_pressure_tolerance(data, T)
    ideal_scale = R * T * max(data.nL, data.nV) / NUMBER_DENSITY_FACTOR
    pressure_scale = max(abs(data.PL), abs(data.PV))
    return max(
        2.0e-7 * pressure_scale,
        512.0 * eps(Float64) * ideal_scale
    )
end

function _limited_step(step)
    all(isfinite, step) || return nothing
    factor = max(1.0, abs(step[1]) / 1.25, abs(step[2]) / 1.25)
    if length(step) == 3
        factor = max(factor, abs(step[3]) / 6.0)
    end
    return step / factor
end

function _line_search(q, data, step, T, x, model, cL)
    limited = _limited_step(step)
    limited === nothing && return nothing
    oldnorm = norm(data.r, Inf)
    alpha = 1.0
    for attempt in 1:22
        trialq = q + alpha * limited
        trial = _coexist_data(trialq, T, x, model, cL)
        if trial !== nothing
            newnorm = norm(trial.r, Inf)
            if newnorm < oldnorm * (1.0 - 1.0e-4 * alpha)
                return (q = trialq, data = trial)
            end
        end
        alpha *= 0.5
    end
    return nothing
end

function _solve_coexistence(T, x, model, cL, seed)
    q = copy(seed)
    data = _coexist_data(q, T, x, model, cL)
    data === nothing && return nothing
    nv = length(q)

    for iteration in 1:90
        if norm(data.r, Inf) <= 2.0e-9 &&
           abs(data.PL - data.PV) <= _coexist_pressure_tolerance(data, T)
            return data
        end

        J = Matrix{Float64}(undef, nv, nv)
        for j in 1:nv
            h = 1.0e-5 * max(1.0, abs(q[j]))
            qp = copy(q)
            qm = copy(q)
            qp[j] += h
            qm[j] -= h
            plus = _coexist_data(qp, T, x, model, cL)
            minus = _coexist_data(qm, T, x, model, cL)
            if plus !== nothing && minus !== nothing
                J[:, j] = (plus.r - minus.r) / (2.0 * h)
            elseif plus !== nothing
                J[:, j] = (plus.r - data.r) / h
            elseif minus !== nothing
                J[:, j] = (data.r - minus.r) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing

        accepted = nothing
        step = try
            J \ (-data.r)
        catch err
            if err isa SingularException || err isa LAPACKException
                nothing
            else
                rethrow()
            end
        end
        if step !== nothing
            accepted = _line_search(q, data, step, T, x, model, cL)
        end

        if accepted === nothing
            JTJ = transpose(J) * J
            gradient = transpose(J) * data.r
            regularization_scale = max(1.0, maximum(abs, JTJ))
            for damping in (1.0e-8, 1.0e-5, 1.0e-2, 1.0)
                regularized = JTJ + (damping * regularization_scale) * I
                step = try
                    regularized \ (-gradient)
                catch err
                    if err isa SingularException || err isa LAPACKException
                        nothing
                    else
                        rethrow()
                    end
                end
                step === nothing && continue
                accepted = _line_search(q, data, step, T, x, model, cL)
                accepted !== nothing && break
            end
        end

        accepted === nothing && return nothing
        q = accepted.q
        data = accepted.data
    end

    if norm(data.r, Inf) <= 2.0e-9 &&
       abs(data.PL - data.PV) <= _coexist_pressure_tolerance(data, T)
        return data
    end
    return nothing
end

function _seed(etaL, etaV, y)
    etaV = clamp(etaV, 1.0e-14, min(0.18, 0.65 * etaL))
    if length(y) == 1
        return [log(etaL), log(etaV)]
    end
    return [log(etaL), log(etaV), log(y[1]) - log(y[2])]
end

function _bubble_seeds(T, x, model, cL)
    liquid_etas = Float64[]
    lowpressure_roots = _density_roots(T, 1.0, x, model, cL)
    if !isempty(lowpressure_roots) && last(lowpressure_roots).eta > 0.08
        push!(liquid_etas, last(lowpressure_roots).eta)
    end
    append!(liquid_etas, (0.45, 0.35, 0.55, 0.25, 0.15))
    unique!(liquid_etas)

    seeds = Vector{Float64}[]
    for etaL in liquid_etas
        nL = etaL / cL.eta_factor
        liquid = _chemical(nL, T, x, model, cL)
        logweights = [log(x[i]) + liquid.mu[i] for i in eachindex(x)]
        all(isfinite, logweights) || continue

        if length(x) == 1
            yguess = [1.0]
            logsum = logweights[1]
        else
            yguess = _logistic_pair(clamp(logweights[1] - logweights[2], -600.0, 600.0))
            largest = maximum(logweights)
            logsum = largest + log(sum(exp.(logweights .- largest)))
        end

        cV = _context(T, yguess, model)
        log_etaV = log(nL) + logsum + log(cV.eta_factor)
        estimated_etaV = exp(clamp(
            log_etaV, log(1.0e-12), log(min(0.12, 0.6 * etaL))
        ))

        for factor in (1.0, 0.1, 10.0)
            push!(seeds, _seed(etaL, factor * estimated_etaV, yguess))
        end

        if length(x) == 1
            for etaV in (1.0e-8, 1.0e-5, 0.001, 0.01, 0.05, 0.10)
                push!(seeds, _seed(etaL, etaV, [1.0]))
            end
        else
            for y in (copy(x), [0.9, 0.1], [0.1, 0.9], [0.5, 0.5])
                for etaV in (0.0002, 0.005, 0.04, 0.10)
                    push!(seeds, _seed(etaL, etaV, y))
                end
            end
        end
    end
    return seeds
end

function _accept_coexistence(data, T, x, model, cL)
    data.PL > 0.0 && data.PV > 0.0 || return false
    data.etaL > data.etaV * (1.0 + 1.0e-6) || return false
    norm(data.r, Inf) <= 2.0e-9 || return false
    abs(data.PL - data.PV) <= _coexist_pressure_tolerance(data, T) || return false

    liquid_slope = _eta_eval(data.etaL, T, cL).dp
    vapor_slope = _eta_eval(data.etaV, T, data.cV).dp
    isfinite(liquid_slope) && isfinite(vapor_slope) || return false
    liquid_slope > 0.0 && vapor_slope > 0.0 || return false

    P = 0.5 * (data.PL + data.PV)
    liquid_roots = _density_roots(T, P, x, model, cL)
    vapor_roots = _density_roots(T, P, data.y, model, data.cV)
    isempty(liquid_roots) && return false
    isempty(vapor_roots) && return false

    # Reject an equilibrium on an interior or incorrect density branch.
    abs(last(liquid_roots).eta - data.etaL) <= 2.0e-5 * data.etaL || return false
    abs(first(vapor_roots).eta - data.etaV) <= 2.0e-5 * data.etaV || return false
    return true
end

function _find_coexistence(T, x, model)
    cL = _context(T, x, model)
    seeds = _bubble_seeds(T, x, model, cL)
    for seed in seeds
        data = _solve_coexistence(T, x, model, cL, seed)
        data === nothing && continue
        if _accept_coexistence(data, T, x, model, cL)
            return data
        end
    end
    return nothing
end

function _bubble_failure(n)
    return (
        P_Pa = NaN,
        y_vapor = fill(NaN, n),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        message = "No distinct mechanically stable liquid-vapor equilibrium was found."
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a binary isothermal bubble point using explicit component parameters.
Zero-composition endpoints are evaluated as pure-fluid saturation. A
one-component input is also accepted for pure saturation.

On numerical failure or when no distinct coexistence solution is found,
returns `converged=false` with NaN result fields. Invalid inputs raise an error.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = _positive(T_K, "temperature")
    x, model = _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(x))
    active = findall(v -> v > 0.0, x)

    if length(active) == 1
        index = active[1]
        pure_model = _Model(
            [model.m[index]],
            [model.sigma[index]],
            [model.epsilon[index]],
            zeros(1, 1)
        )
        data = _find_coexistence(T, [1.0], pure_model)
        data === nothing && return _bubble_failure(length(x))
        y = zeros(length(x))
        y[index] = 1.0
    else
        data = _find_coexistence(T, x, model)
        data === nothing && return _bubble_failure(length(x))
        y = data.y / sum(data.y)
    end

    P = 0.5 * (data.PL + data.PV)
    rhoL = data.nL / NUMBER_DENSITY_FACTOR
    rhoV = data.nV / NUMBER_DENSITY_FACTOR

    return (
        P_Pa = P,
        y_vapor = y,
        rho_liquid_mol_m3 = rhoL,
        rho_vapor_mol_m3 = rhoV,
        rho_liquid_kg_m3 = rhoL * sum(x .* mass) * 1.0e-3,
        rho_vapor_kg_m3 = rhoV * sum(y .* mass) * 1.0e-3,
        pressure_residual_Pa = data.PL - data.PV,
        chemical_equilibrium_residual = maximum(abs, data.r[2:end]),
        converged = true,
        message = "Converged distinct liquid-vapor equilibrium."
    )
end

end