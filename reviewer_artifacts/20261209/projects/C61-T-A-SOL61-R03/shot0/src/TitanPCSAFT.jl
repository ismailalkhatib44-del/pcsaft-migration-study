module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-8

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, error::ConvergenceError) = print(io, error.message)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

# A directional dual number supplies exact first derivatives of the
# implemented Helmholtz expression without external differentiation packages.
struct D1
    v::Float64
    d::Float64
end

value(x::Real) = Float64(x)
value(x::D1) = x.v

Base.:+(a::D1, b::D1) = D1(a.v + b.v, a.d + b.d)
Base.:+(a::D1, b::Real) = D1(a.v + b, a.d)
Base.:+(a::Real, b::D1) = b + a
Base.:+(a::D1) = a

Base.:-(a::D1) = D1(-a.v, -a.d)
Base.:-(a::D1, b::D1) = D1(a.v - b.v, a.d - b.d)
Base.:-(a::D1, b::Real) = D1(a.v - b, a.d)
Base.:-(a::Real, b::D1) = D1(a - b.v, -b.d)

Base.:*(a::D1, b::D1) = D1(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::D1, b::Real) = D1(a.v * b, a.d * b)
Base.:*(a::Real, b::D1) = b * a

function Base.:/(a::D1, b::D1)
    q = a.v / b.v
    D1(q, (a.d - q * b.d) / b.v)
end
Base.:/(a::D1, b::Real) = D1(a.v / b, a.d / b)
function Base.:/(a::Real, b::D1)
    q = a / b.v
    D1(q, -q * b.d / b.v)
end

function Base.:^(a::D1, n::Integer)
    n == 0 && return D1(1.0, 0.0)
    D1(a.v^n, n * a.v^(n - 1) * a.d)
end

function Base.exp(a::D1)
    v = exp(a.v)
    D1(v, v * a.d)
end
Base.log(a::D1) = D1(log(a.v), a.d / a.v)
Base.log1p(a::D1) = D1(log1p(a.v), a.d / (1.0 + a.v))

# Rows correspond to polynomial powers 0 through 6. Columns are the
# constant, first chain-length correction, and second correction.
const A_COEFFS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const B_COEFFS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

function _scalar_positive(input, name)
    input isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(input)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    v
end

function _vector(input, name)
    (input isa AbstractVector || input isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, input) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(input))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    result
end

function _prepare(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all component vectors must have equal lengths"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("segment energies must be nonnegative"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    xx, Parameters(mm, ss, ee, kk)
end

function _masses(input, n)
    masses = _vector(input, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    masses
end

# This internal function deliberately does not normalize x. Chemical-potential
# derivatives require independent mole-fraction derivatives at fixed total
# molecular number density, followed by the composition projection in A.33.
function _core(T, rho, x, p::Parameters)
    n = length(x)
    diam = [
        p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        for i in 1:n
    ]
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        xm = x[i] * p.m[i]
        s0 += xm
        s1 += xm * diam[i]
        s2 += xm * diam[i]^2
        s3 += xm * diam[i]^3
    end
    mb = s0
    number_density = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * number_density * s3
    ev = value(eta)
    isfinite(ev) && 0.0 <= ev < ETA_MAX ||
        throw(DomainError(ev, "packing fraction is outside the physical search domain"))
    u = 1.0 - eta
    z2 = eta * s2 / s3

    # Algebraic factoring of A.6 removes divisions by vanishing density.
    # It also gives the exact zero-density limit using log1p.
    l = s1 * s2 / (s0 * s3)
    q = s2^3 / (s0 * s3^2)
    ahs = 3.0 * l * eta / u +
          q * eta / u^2 +
          (q - 1.0) * log1p(-eta)
    zhs = eta / u +
          3.0 * l * eta / u^2 +
          q * (3.0 - eta) * eta^2 / u^3

    ahc = mb * ahs
    zhc = mb * zhs
    for i in 1:n
        contact_distance = diam[i] / 2.0
        gm1 = eta / u +
              3.0 * contact_distance * z2 / u^2 +
              2.0 * contact_distance^2 * z2^2 / u^3
        g = 1.0 + gm1
        rho_dg = eta / u^2 +
                 contact_distance *
                 (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
                 contact_distance^2 *
                 (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        chain_weight = x[i] * (p.m[i] - 1.0)
        ahc -= chain_weight * log1p(gm1)
        zhc -= chain_weight * rho_dg / g
    end

    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    i1 = 0.0
    i2 = 0.0
    deta_i1 = 0.0
    deta_i2 = 0.0
    power = 1.0
    for j in 1:7
        ac = A_COEFFS[j]
        bc = B_COEFFS[j]
        a = ac[1] + f1 * ac[2] + f2 * ac[3]
        b = bc[1] + f1 * bc[2] + f2 * bc[3]
        i1 += a * power
        i2 += b * power
        deta_i1 += j * a * power
        deta_i2 += j * b * power
        power *= eta
    end

    f = (8.0 * eta - 2.0 * eta^2) / u^4
    h = (20.0 * eta - 27.0 * eta^2 +
         12.0 * eta^3 - 2.0 * eta^4) / (u^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + mb * f + (1.0 - mb) * h)
    c2 = -c1^2 * (
        mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - mb) * (2.0 * eta^3 + 12.0 * eta^2 -
        48.0 * eta + 40.0) / (u^3 * (2.0 - eta)^3)
    )

    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sigma_ij = 0.5 * p.sigma[i] + 0.5 * p.sigma[j]
        epsilon_ij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
                     (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigma_ij^3
        e1 += weight * epsilon_ij
        e2 += weight * epsilon_ij^2
    end

    adisp = -2.0 * pi * number_density * i1 * e1 -
             pi * number_density * mb * c1 * i2 * e2
    zdisp = -2.0 * pi * number_density * deta_i1 * e1 -
             pi * number_density * mb *
             (c1 * deta_i2 + c2 * eta * i2) * e2

    (a = ahc + adisp, Z = 1.0 + zhc + zdisp, eta = eta,
     ahc = ahc, adisp = adisp)
end

function _chemical(T, rho, x, p)
    base = _core(T, rho, x, p)
    derivatives = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        xd = [D1(x[j], j == k ? 1.0 : 0.0) for j in eachindex(x)]
        derivatives[k] = _core(T, rho, xd, p).a.d
    end
    projection = sum(x .* derivatives)
    mu = [base.a + base.Z - 1.0 + v - projection for v in derivatives]
    (a = base.a, Z = base.Z, eta = base.eta, mu = mu)
end

function _density_scale(T, x, p)
    s3 = sum(
        x[i] * p.m[i] *
        (p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T)))^3
        for i in eachindex(x)
    )
    6.0 / (pi * NUMBER_DENSITY_FACTOR * s3)
end

function _pressure_density(T, rho, x, p)
    rd = D1(rho, 1.0)
    result = _core(T, rd, x, p)
    pressure = R * T * rd * result.Z
    pressure.v, pressure.d
end

function _pressure_eta(T, eta, x, p, scale)
    rd = D1(scale * eta, scale)
    result = _core(T, rd, x, p)
    pressure = R * T * rd * result.Z
    pressure.v, pressure.d
end

function _eta_pressure(T, eta, x, p, scale)
    rho = scale * eta
    R * T * rho * _core(T, rho, x, p).Z
end

function _bisect(f, a, b; ftol = 0.0, maxiter = 200)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ConvergenceError("nonfinite scalar root bracket"))
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ConvergenceError("scalar root is not bracketed"))
    for iteration in 1:maxiter
        mid = a + 0.5 * (b - a)
        fm = f(mid)
        isfinite(fm) ||
            throw(ConvergenceError("nonfinite value during scalar root search"))
        if abs(fm) <= ftol ||
           b - a <= 8.0 * eps(Float64) * max(abs(mid), 1.0e-100) ||
           mid == a || mid == b
            return mid
        end
        if signbit(fa) == signbit(fm)
            a = mid
            fa = fm
        else
            b = mid
            fb = fm
        end
    end
    a + 0.5 * (b - a)
end

# Scan both pressure and its derivative. Inserting stationary points makes
# roots on opposite sides of a pressure extremum separately bracketable,
# including cases where the original pressure samples have equal signs.
function _density_roots(T, P, x, p)
    scale = _density_scale(T, x, p)
    upper = ETA_MAX * (1.0 - 1.0e-10)
    nodes = sort!(unique(vcat(
        [0.0],
        exp.(collect(range(log(1.0e-14), log(0.01); length = 100))),
        collect(range(0.01, upper; length = 400))
    )))
    pressures = Vector{Float64}(undef, length(nodes))
    slopes = similar(pressures)
    for i in eachindex(nodes)
        pressures[i], slopes[i] = _pressure_eta(T, nodes[i], x, p, scale)
    end
    all(isfinite, pressures) && all(isfinite, slopes) ||
        throw(ConvergenceError("nonfinite pressure curve"))

    points = [(nodes[i], pressures[i]) for i in eachindex(nodes)]
    for i in 1:(length(nodes) - 1)
        if slopes[i] == 0.0
            push!(points, (nodes[i], pressures[i]))
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            derivative = e -> _pressure_eta(T, e, x, p, scale)[2]
            stationary = _bisect(derivative, nodes[i], nodes[i + 1])
            push!(points, (stationary, _eta_pressure(T, stationary, x, p, scale)))
        end
    end
    sort!(points; by = first)
    etas = Float64[]
    residual = e -> _eta_pressure(T, e, x, p, scale) - P
    for i in 1:(length(points) - 1)
        a, pa = points[i]
        b, pb = points[i + 1]
        fa = pa - P
        fb = pb - P
        if fa == 0.0 && a > 0.0
            push!(etas, a)
        end
        if b > a && signbit(fa) != signbit(fb) && fa != 0.0 && fb != 0.0
            root = _bisect(residual, a, b; ftol = 2.0e-12 * P)
            push!(etas, root)
        end
    end
    points[end][2] == P && push!(etas, points[end][1])
    sort!(etas)

    roots = Float64[]
    for eta in etas
        eta > 0.0 || continue
        pressure, slope = _pressure_eta(T, eta, x, p, scale)
        slope > 0.0 && pressure > 0.0 || continue
        abs(pressure - P) / P <= 1.0e-7 || continue
        rho = eta * scale
        if isempty(roots) ||
           abs(rho - roots[end]) > 1.0e-8 * max(rho, roots[end])
            push!(roots, rho)
        end
    end
    isempty(roots) && throw(ConvergenceError(
        "no mechanically stable density root was resolved below the packing limit"
    ))
    roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. External units
are SI, except sigma_A in angstrom. Zero density returns the ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar_positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, parameters = _prepare(x, m, sigma_A, epsilon_K, kij)
    result = _core(T, rho, xx, parameters)
    P = R * T * rho * result.Z
    A = R * T * result.a
    all(isfinite, (P, A, result.Z)) ||
        throw(ConvergenceError("nonfinite fixed-density properties"))
    (P_Pa = P, Z = result.Z, Ares_J_mol = A,
     eta = result.eta, converged = true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "vapor", "liquid", or "stable". Vapor/liquid select the lowest/highest
mechanically stable density root. Stable minimizes homogeneous Gibbs energy
over the resolved roots at the specified composition.

Sres_J_mol_K is the residual entropy relative to an ideal gas at the same
temperature and density, as in the supplied public reference table.
Sres_PT_J_mol_K additionally gives the same-pressure residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _scalar_positive(T_K, "T_K")
    P = _scalar_positive(P_Pa, "P_Pa")
    xx, parameters = _prepare(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selected_phase = lowercase(String(phase))
    selected_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, xx, parameters)
    if selected_phase == "vapor"
        rho = first(roots)
    elseif selected_phase == "liquid"
        rho = last(roots)
    else
        gibbs = [
            begin
                b = _core(T, r, xx, parameters)
                b.a + b.Z - 1.0 - log(b.Z)
            end for r in roots
        ]
        rho = roots[argmin(gibbs)]
    end

    result = _chemical(T, rho, xx, parameters)
    aT = _core(D1(T, 1.0), rho, xx, parameters).a.d
    Z = result.Z
    Z > 0.0 || throw(ConvergenceError("selected state has nonpositive Z"))
    lnphi = result.mu .- log(Z)
    A = R * T * result.a
    U = -R * T^2 * aT
    H = R * T * (Z - 1.0 - T * aT)
    Sdensity = -R * (result.a + T * aT)
    Spressure = Sdensity + R * log(Z)
    Gpressure = R * T * (result.a + Z - 1.0 - log(Z))
    Pcalc = R * T * rho * Z
    relative_residual = (Pcalc - P) / P
    all(isfinite, (A, U, H, Sdensity, Spressure, Gpressure, Z)) &&
        all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite homogeneous-state properties"))
    abs(relative_residual) <= 1.0e-7 ||
        throw(ConvergenceError("density root failed pressure verification"))

    (rho_mol_m3 = rho,
     rho_mass_kg_m3 = rho * sum(xx .* masses) * 1.0e-3,
     Z = Z,
     Ares_J_mol = A,
     Hres_J_mol = H,
     Sres_J_mol_K = Sdensity,
     Sres_PT_J_mol_K = Spressure,
     Ures_J_mol = U,
     Gres_PT_J_mol = Gpressure,
     lnphi = lnphi,
     mu_res_over_RT = result.mu,
     eta = result.eta,
     P_calculated_Pa = Pcalc,
     pressure_residual_relative = relative_residual,
     density_roots_mol_m3 = roots,
     converged = true)
end

# Preserve both mole fractions accurately even when one is very small.
function _vapor_composition(w)
    if w >= 0.0
        q = exp(-w)
        [1.0 / (1.0 + q), q / (1.0 + q)]
    else
        q = exp(w)
        [q / (1.0 + q), 1.0 / (1.0 + q)]
    end
end

function _safe_residual(f, u)
    try
        result = f(u)
        result === nothing && return nothing
        all(isfinite, result[1]) || return nothing
        result
    catch error
        if error isa DomainError || error isa OverflowError ||
           error isa ConvergenceError
            return nothing
        end
        rethrow()
    end
end

function _line_step(residual, u, f, step)
    all(isfinite, step) || return nothing
    largest = maximum(abs, step)
    largest > 1.5 && (step = step * (1.5 / largest))
    merit = sum(abs2, f)
    alpha = 1.0
    for trial in 1:25
        next_u = u + alpha * step
        candidate = _safe_residual(residual, next_u)
        if candidate !== nothing
            next_f, data = candidate
            if sum(abs2, next_f) <= merit * (1.0 - 1.0e-4 * alpha) ||
               maximum(abs, next_f) <= 2.0e-11
                return next_u, next_f, data
            end
        end
        alpha *= 0.5
    end
    nothing
end

function _damped_newton(residual, initial; maxiter = 100)
    u = copy(initial)
    initial_result = _safe_residual(residual, u)
    initial_result === nothing && return nothing
    f, data = initial_result
    n = length(u)
    for iteration in 1:maxiter
        if maximum(abs, f) <= 2.0e-11
            return (u = u, f = f, data = data, iterations = iteration)
        end
        jacobian = Matrix{Float64}(undef, n, n)
        for j in 1:n
            h = 2.0e-5
            plus = copy(u)
            minus = copy(u)
            plus[j] += h
            minus[j] -= h
            fp = _safe_residual(residual, plus)
            fm = _safe_residual(residual, minus)
            if fp !== nothing && fm !== nothing
                jacobian[:, j] = (fp[1] - fm[1]) / (2.0 * h)
            elseif fp !== nothing
                jacobian[:, j] = (fp[1] - f) / h
            elseif fm !== nothing
                jacobian[:, j] = (f - fm[1]) / h
            else
                return nothing
            end
        end
        all(isfinite, jacobian) || return nothing

        step = try
            jacobian \ (-f)
        catch error
            error isa SingularException || rethrow()
            nothing
        end
        accepted = step === nothing ? nothing :
                   _line_step(residual, u, f, step)
        if accepted === nothing
            # Regularized least squares offers a descent direction when the
            # undamped Newton step is singular or leaves the admissible region.
            jt = transpose(jacobian)
            for damping in (1.0e-8, 1.0e-5, 1.0e-2, 1.0)
                regularized_step = try
                    (jt * jacobian + damping * I) \ (-jt * f)
                catch error
                    error isa SingularException || rethrow()
                    nothing
                end
                regularized_step === nothing && continue
                accepted = _line_step(residual, u, f, regularized_step)
                accepted !== nothing && break
            end
        end
        accepted === nothing && return nothing
        u, f, data = accepted
    end
    nothing
end

function _coexistence_residual(T, x, p, active, u)
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    isfinite(rhoL) && isfinite(rhoV) && rhoV > 0.0 ||
        return nothing
    rhoL > rhoV * 1.00001 || return nothing
    y = length(active) == 2 ? _vapor_composition(u[3]) : copy(x)
    L = _chemical(T, rhoL, x, p)
    V = _chemical(T, rhoV, y, p)
    PL = R * T * rhoL * L.Z
    PV = R * T * rhoV * V.Z

    # At fixed T, fugacity/(RT) = x_i*rho*exp(mu_i^res/(RT)).
    # This form remains usable during iterations with negative trial pressure.
    f = Float64[L.Z - (rhoV / rhoL) * V.Z]
    for i in active
        push!(f, log(x[i]) + log(rhoL) + L.mu[i] -
                 log(y[i]) - log(rhoV) - V.mu[i])
    end
    data = (rhoL = rhoL, rhoV = rhoV, PL = PL, PV = PV,
            y = y, L = L, V = V)
    f, data
end

function _pressure_coexistence_residual(T, x, p, active, u)
    P = exp(u[1])
    isfinite(P) && P > 0.0 || return nothing
    y = length(active) == 2 ? _vapor_composition(u[2]) : copy(x)
    rhoL = last(_density_roots(T, P, x, p))
    rhoV = first(_density_roots(T, P, y, p))
    rhoL > rhoV * 1.00001 || return nothing
    L = _chemical(T, rhoL, x, p)
    V = _chemical(T, rhoV, y, p)
    f = [
        log(x[i]) + L.mu[i] - log(L.Z) -
        log(y[i]) - V.mu[i] + log(V.Z)
        for i in active
    ]
    data = (rhoL = rhoL, rhoV = rhoV,
            PL = R * T * rhoL * L.Z,
            PV = R * T * rhoV * V.Z,
            y = y, L = L, V = V)
    f, data
end

function _acceptable_coexistence(data, T, x, p)
    data.rhoL > data.rhoV * 1.0001 || return false
    data.PL > 0.0 && data.PV > 0.0 || return false
    P = 0.5 * data.PL + 0.5 * data.PV
    isfinite(P) && abs(data.PL - data.PV) / P < 1.0e-7 ||
        return false
    slopeL = _pressure_density(T, data.rhoL, x, p)[2]
    slopeV = _pressure_density(T, data.rhoV, data.y, p)[2]
    isfinite(slopeL) && isfinite(slopeV) &&
        slopeL > 0.0 && slopeV > 0.0 || return false
    for i in eachindex(x)
        x[i] == 0.0 && continue
        difference = log(x[i]) + log(data.rhoL) + data.L.mu[i] -
                     log(data.y[i]) - log(data.rhoV) - data.V.mu[i]
        abs(difference) < 1.0e-8 || return false
    end
    true
end

function _bubble_output(data, iterations, T, x, masses)
    P = 0.5 * data.PL + 0.5 * data.PV
    residuals = [
        x[i] == 0.0 ? 0.0 :
        log(x[i]) + log(data.rhoL) + data.L.mu[i] -
        log(data.y[i]) - log(data.rhoV) - data.V.mu[i]
        for i in eachindex(x)
    ]
    (P_Pa = P,
     y_vapor = copy(data.y),
     rho_liquid_mol_m3 = data.rhoL,
     rho_vapor_mol_m3 = data.rhoV,
     rho_liquid_mass_kg_m3 = data.rhoL * sum(x .* masses) * 1.0e-3,
     rho_vapor_mass_kg_m3 = data.rhoV * sum(data.y .* masses) * 1.0e-3,
     lnphi_liquid = data.L.mu .- log(data.L.Z),
     lnphi_vapor = data.V.mu .- log(data.V.Z),
     pressure_residual_liquid = (data.PL - P) / P,
     pressure_residual_vapor = (data.PV - P) / P,
     log_fugacity_residual = residuals,
     iterations = iterations,
     converged = true)
end

function _bubble_seed(T, x, p, active, rhoL)
    L = _chemical(T, rhoL, x, p)
    logq = [log(x[i]) + log(rhoL) + L.mu[i] for i in active]
    all(isfinite, logq) || return nothing
    largest = maximum(logq)
    logv = largest + log(sum(exp(v - largest) for v in logq))
    w = length(active) == 2 ? clamp(logq[1] - logq[2], -690.0, 690.0) : 0.0
    y = length(active) == 2 ? _vapor_composition(w) : copy(x)
    (logv = logv, w = w, y = y)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point from pressure and component-fugacity
equality. Pure endpoints reduce to saturation of the present component.
No empirical critical-property or vapor-pressure correlation is required.
A ConvergenceError is raised if distinct stable phases cannot be resolved.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _scalar_positive(T_K, "T_K")
    x, parameters = _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two component entries"))
    masses = _masses(molar_mass_g_mol, 2)
    active = findall(v -> v > 0.0, x)
    scale = _density_scale(T, x, parameters)
    liquid_seeds = Float64[]

    # A low-pressure liquid root is useful when it exists. Positive-pressure
    # liquid spinodals can exclude it; independent packing-fraction starts
    # cover that situation without treating a gas root as a liquid seed.
    Psmall = R * T * scale * 1.0e-6
    try
        roots = _density_roots(T, Psmall, x, parameters)
        last(roots) / scale > 0.12 && push!(liquid_seeds, last(roots))
    catch error
        error isa ConvergenceError || rethrow()
    end
    append!(liquid_seeds, scale .* [0.35, 0.45, 0.55, 0.25, 0.62])
    liquid_seeds = unique(liquid_seeds)
    residual = u -> _coexistence_residual(T, x, parameters, active, u)

    for rhoL in liquid_seeds
        seed = _bubble_seed(T, x, parameters, active, rhoL)
        seed === nothing && continue
        vapor_scale = _density_scale(T, seed.y, parameters)
        for factor in (1.0, 0.35, 2.0)
            logrhoV = clamp(seed.logv + log(factor),
                            log(rhoL) - 35.0, log(rhoL * 0.45))
            rhoV = min(exp(logrhoV), 0.25 * vapor_scale)
            initial = length(active) == 2 ?
                      [log(rhoL), log(rhoV), seed.w] :
                      [log(rhoL), log(rhoV)]
            solution = _damped_newton(residual, initial)
            if solution !== nothing &&
               _acceptable_coexistence(solution.data, T, x, parameters)
                return _bubble_output(
                    solution.data, solution.iterations, T, x, masses
                )
            end
        end
    end

    # A second formulation uses pressure and vapor composition, with density
    # roots explicitly constrained to their vapor/liquid branches.
    pressure_residual = u ->
        _pressure_coexistence_residual(T, x, parameters, active, u)
    for rhoL in liquid_seeds
        seed = _bubble_seed(T, x, parameters, active, rhoL)
        seed === nothing && continue
        logPestimate = log(R * T) + seed.logv
        for factor in (0.2, 0.5, 1.0, 2.0)
            logP = clamp(logPestimate + log(factor),
                         log(R * T * scale) - 30.0,
                         log(R * T * scale) + 3.0)
            initial = length(active) == 2 ?
                      [logP, seed.w] : [logP]
            solution = _damped_newton(pressure_residual, initial; maxiter = 80)
            if solution !== nothing &&
               _acceptable_coexistence(solution.data, T, x, parameters)
                return _bubble_output(
                    solution.data, solution.iterations, T, x, masses
                )
            end
        end
    end
    throw(ConvergenceError(
        "bubble point did not converge to distinct mechanically stable phases; " *
        "the temperature/composition may lie outside the coexistence region"
    ))
end

end