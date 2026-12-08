module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const MOLAR_TO_NUMBER = AVOGADRO * 1.0e-30
const CLOSE_PACKING = pi / (3 * sqrt(2.0))
const ETA_MAX = CLOSE_PACKING * (1 - 1.0e-12)
const COMPLEX_STEP = 1.0e-20

# Full precision constants from the supplied Gross implementation.
# Each row contains the three chain-length expansion coefficients.
const ACOEF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)
const BCOEF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

# A univariate second-order forward derivative. Its second component is
# the first derivative, and its third is the second derivative, not a
# Taylor coefficient. It is used only for differentiation in eta.
struct Jet2
    v::Float64
    d::Float64
    dd::Float64
end

Base.:+(a::Jet2, b::Jet2) = Jet2(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet2, b::Real) = Jet2(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet2) = b + a
Base.:-(a::Jet2) = Jet2(-a.v, -a.d, -a.dd)
Base.:-(a::Jet2, b::Jet2) = a + (-b)
Base.:-(a::Jet2, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet2) = a + (-b)
Base.:*(a::Jet2, b::Jet2) = Jet2(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2 * a.d * b.d + a.v * b.dd,
)
Base.:*(a::Jet2, b::Real) = Jet2(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet2) = b * a
Base.inv(a::Jet2) = Jet2(
    inv(a.v),
    -a.d / a.v^2,
    2 * a.d^2 / a.v^3 - a.dd / a.v^2,
)
Base.:/(a::Jet2, b::Jet2) = a * inv(b)
Base.:/(a::Jet2, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet2) = a * inv(b)

function Base.:^(a::Jet2, n::Integer)
    n == 0 && return Jet2(1.0, 0.0, 0.0)
    n == 1 && return a
    Jet2(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd +
        n * (n - 1) * a.v^(n - 2) * a.d^2,
    )
end

function Base.log1p(a::Jet2)
    q = 1 + a.v
    Jet2(log1p(a.v), a.d / q, a.dd / q - a.d^2 / q^2)
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(v))
    all(isfinite, result) || throw(ArgumentError("$name must contain finite values"))
    result
end

function _positive_scalar(v, name)
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$name must be finite and positive"))
    z
end

function _validate(T, x, m, sigma, epsilon, kij)
    t = _positive_scalar(T, "temperature in K")
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(z -> z > 0, mm) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(z -> z >= 0, xx) || throw(ArgumentError("mole fractions cannot be negative"))
    total = sum(xx)
    abs(total - 1) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= total

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            average = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = average
            kk[j, i] = average
        end
    end
    t, xx, Parameters(mm, ss, ee, kk)
end

function _masses(masses, n)
    result = _vector(masses, "molar_mass_g_mol")
    length(result) == n || throw(ArgumentError("molar masses have the wrong length"))
    all(z -> z > 0, result) || throw(ArgumentError("molar masses must be positive"))
    result
end

# No normalization takes place inside this function: composition
# differentiation must hold every other mole fraction independently fixed.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = zero(s0 * d[1])
    s2 = zero(s1)
    s3 = zero(s1)
    for i in 1:n
        w = x[i] * p.m[i]
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    aa = ntuple(j -> ACOEF[j][1] + f1 * ACOEF[j][2] + f2 * ACOEF[j][3], 7)
    bb = ntuple(j -> BCOEF[j][1] + f1 * BCOEF[j][2] + f2 * BCOEF[j][3], 7)
    order1 = zero(s0 * d[1] / T)
    order2 = zero(order1)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1 - p.kij[i, j])
        prefactor = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        order1 += prefactor * (eij / T)
        order2 += prefactor * (eij / T)^2
    end
    (
        c = (pi / 6) * s3,
        mbar = s0,
        hsA = s1 * s2 / (s0 * s3),
        hsB = s2^3 / (s0 * s3^2),
        z2scale = s2 / s3,
        d = d,
        chainweights = [x[i] * (p.m[i] - 1) for i in 1:n],
        aa = aa,
        bb = bb,
        order1 = order1,
        order2 = order2,
    )
end

# Reduced molar residual Helmholtz energy Ares/(R*T).
# Factoring out density from the moment ratios avoids all divisions by eta.
# This gives both the value and its derivatives a regular limit at eta = 0.
function _helmholtz(c, eta)
    q = 1 - eta
    ahs = 3 * c.hsA * eta / q +
          c.hsB * eta / q^2 +
          (c.hsB - 1) * log1p(-eta)
    ahc = c.mbar * ahs
    z2 = eta * c.z2scale
    for i in eachindex(c.d)
        h = c.d[i] / 2
        gminus1 = eta / q + 3 * h * z2 / q^2 + 2 * (h * z2)^2 / q^3
        ahc -= c.chainweights[i] * log1p(gminus1)
    end
    I1 = c.aa[7]
    I2 = c.bb[7]
    for j in 6:-1:1
        I1 = I1 * eta + c.aa[j]
        I2 = I2 * eta + c.bb[j]
    end
    denominator = 1 +
        c.mbar * (8 * eta - 2 * eta^2) / q^4 +
        (1 - c.mbar) *
        (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (q * (2 - eta))^2
    C1 = 1 / denominator
    number_density = eta / c.c
    adisp = -2 * pi * number_density * I1 * c.order1 -
            pi * number_density * c.mbar * C1 * I2 * c.order2
    ahc + adisp
end

function _curve(T, c, eta::Float64)
    a = _helmholtz(c, Jet2(eta, 1.0, 0.0))
    Z = 1 + eta * a.d
    stiffness = 1 + 2 * eta * a.d + eta^2 * a.dd
    scale = R * T / (MOLAR_TO_NUMBER * c.c)
    (
        P = scale * eta * Z,
        Z = Z,
        a = a.v,
        stiffness = stiffness,
        dP_deta = scale * stiffness,
    )
end

struct Branch
    lo::Float64
    hi::Float64
    plo::Float64
    phi::Float64
end

function _bisect_zero(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0 && return lo
    fhi == 0 && return hi
    for _ in 1:70
        mid = (lo + hi) / 2
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        fm == 0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    (lo + hi) / 2
end

function _minimum_location(f, lo, hi)
    g = (sqrt(5.0) - 1) / 2
    u = hi - g * (hi - lo)
    v = lo + g * (hi - lo)
    fu, fv = f(u), f(v)
    for _ in 1:44
        if fu < fv
            hi, v, fv = v, u, fu
            u = hi - g * (hi - lo)
            fu = f(u)
        else
            lo, u, fu = u, v, fv
            v = lo + g * (hi - lo)
            fv = f(v)
        end
    end
    fu < fv ? u : v
end

# Locate monotone, mechanically stable portions of an isotherm.
# Searching minima of the derivative also resolves narrow spinodal pairs
# that can be missed by pressure sign changes near a critical point.
function _branches(T, c)
    grid = Float64[0.0]
    append!(grid, exp.(range(log(1.0e-12), log(0.01); length=65)))
    append!(grid, collect(range(0.01, ETA_MAX; length=257))[2:end])
    f(e) = _curve(T, c, e).stiffness
    values = [f(e) for e in grid]
    all(isfinite, values) || return Branch[]
    extrema = Float64[]
    for i in 1:(length(grid) - 1)
        values[i] == 0 && push!(extrema, grid[i])
        if signbit(values[i]) != signbit(values[i + 1])
            push!(extrema, _bisect_zero(f, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if values[i] > 0 && values[i] < values[i - 1] && values[i] < values[i + 1]
            location = _minimum_location(f, grid[i - 1], grid[i + 1])
            if f(location) < 0
                push!(extrema, _bisect_zero(f, grid[i - 1], location))
                push!(extrema, _bisect_zero(f, location, grid[i + 1]))
            end
        end
    end
    sort!(extrema)
    points = Float64[0.0]
    for e in extrema
        if e > points[end] + 2.0e-13 && e < ETA_MAX
            push!(points, e)
        end
    end
    push!(points, ETA_MAX)
    result = Branch[]
    for i in 1:(length(points) - 1)
        lo, hi = points[i], points[i + 1]
        if f((lo + hi) / 2) > 0
            plo = _curve(T, c, lo).P
            phi = _curve(T, c, hi).P
            if isfinite(plo) && isfinite(phi) && phi > plo
                push!(result, Branch(lo, hi, plo, phi))
            end
        end
    end
    result
end

function _root_on_branch(T, c, P, branch::Branch)
    branch.plo <= P <= branch.phi || return nothing
    P == branch.plo && return branch.lo
    P == branch.phi && return branch.hi
    lo, hi = branch.lo, branch.hi
    scale = R * T / (MOLAR_TO_NUMBER * c.c)
    eta = lo == 0 ? min(P / scale, 0.9 * hi) : (lo + hi) / 2
    best_eta = eta
    best_error = Inf
    for _ in 1:110
        point = _curve(T, c, eta)
        residual = point.P - P
        if abs(residual) < best_error
            best_eta, best_error = eta, abs(residual)
        end
        abs(residual) <= 2.0e-12 * max(P, 1.0) && return eta
        if residual > 0
            hi = eta
        else
            lo = eta
        end
        if hi - lo <= 8 * eps(Float64) * max(abs(eta), 1.0e-4)
            return best_eta
        end
        candidate = eta - residual / point.dP_deta
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2
        end
        candidate == eta && return best_eta
        eta = candidate
    end
    nothing
end

function _roots(T, c, P, branches)
    result = Float64[]
    for branch in branches
        root = _root_on_branch(T, c, P, branch)
        if root !== nothing && root > 0
            if isempty(result) || abs(root - result[end]) > 1.0e-12
                push!(result, root)
            end
        end
    end
    result
end

function _edge_eta(T, c, P, branches, liquid::Bool)
    indices = liquid ? (length(branches):-1:1) : (1:length(branches))
    for i in indices
        root = _root_on_branch(T, c, P, branches[i])
        root !== nothing && root > 0 && return root
    end
    nothing
end

# Chemical potentials in units R*T, residual relative to an ideal gas
# at the same T and total density. Complex steps differentiate x without
# a constraint on sum(x). The thermodynamic projection restores the
# physical mole-number derivative.
function _chemical(T, rho, x, p, c, target_pressure)
    eta = rho * MOLAR_TO_NUMBER * c.c
    a = _helmholtz(c, eta)
    Z = target_pressure / (rho * R * T)
    gradients = Vector{Float64}(undef, length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += im * COMPLEX_STEP
        cc = _context(T, xc, p)
        ac = _helmholtz(cc, rho * MOLAR_TO_NUMBER * cc.c)
        gradients[i] = imag(ac) / COMPLEX_STEP
    end
    mean_gradient = sum(x .* gradients)
    mu = [a + Z - 1 + (gradients[i] - mean_gradient) for i in eachindex(x)]
    (mu = mu, a = a, Z = Z)
end

function _state_failure(n, message)
    (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        Sres_TP_J_mol_K = NaN,
        Gres_J_mol = NaN,
        lnphi = fill(NaN, n),
        converged = false,
        message = message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT isotherm at a specified molar density.
Zero density returns the ideal-gas limit. Negative pressures are retained
when the specified density lies in a tensile or unstable portion of the EOS.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _context(T, xx, p)
    eta = rho * MOLAR_TO_NUMBER * c.c
    eta < CLOSE_PACKING ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    point = _curve(T, c, eta)
    ok = all(isfinite, (point.P, point.Z, point.a, point.stiffness))
    (
        P_Pa = point.P,
        Z = point.Z,
        Ares_J_mol = R * T * point.a,
        converged = ok,
        eta = eta,
        dP_drho_Pa_m3_mol = R * T * point.stiffness,
        mechanically_stable = point.stiffness > 0,
        message = ok ? "evaluated" : "nonfinite EOS evaluation",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
The first two select the lowest/highest mechanically stable density root.
"stable" minimizes Gibbs energy among these same-composition roots.

Sres_J_mol_K uses the same-temperature, same-density ideal-gas reference,
as in the supplied public table. Sres_TP_J_mol_K additionally includes
R*log(Z), giving the same-temperature, same-pressure entropy departure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_scalar(P_Pa, "pressure in Pa")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    c = _context(T, xx, p)
    branches = _branches(T, c)
    roots = _roots(T, c, P, branches)
    isempty(roots) && return _state_failure(length(xx), "no stable density root in the physical interval")

    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        gibbs = [
            begin
                rho_i = e / (MOLAR_TO_NUMBER * c.c)
                z_i = P / (rho_i * R * T)
                _helmholtz(c, e) + z_i - 1 - log(z_i)
            end for e in roots
        ]
        roots[argmin(gibbs)]
    end
    rho = eta / (MOLAR_TO_NUMBER * c.c)
    chemical = _chemical(T, rho, xx, p, c, P)
    ct = _context(T + im * COMPLEX_STEP, xx, p)
    at = _helmholtz(ct, rho * MOLAR_TO_NUMBER * ct.c)
    da_dT = imag(at) / COMPLEX_STEP
    a, Z = chemical.a, chemical.Z
    Ares = R * T * a
    Hres = R * T * (-T * da_dT + Z - 1)
    Sres = R * (-T * da_dT - a)
    Stp = Sres + R * log(Z)
    Gres = R * T * (a + Z - 1 - log(Z))
    lnphi = chemical.mu .- log(Z)
    mass_density = rho * sum(xx .* masses) / 1000
    calculated = _curve(T, c, eta)
    scale = R * T / (MOLAR_TO_NUMBER * c.c)
    pressure_error = calculated.P - P
    ok = all(isfinite, (rho, Z, Ares, Hres, Sres, Stp, Gres, mass_density)) &&
         all(isfinite, lnphi) &&
         abs(pressure_error) <= max(1.0e-6, 2.0e-9 * P, 1.0e-10 * scale) &&
         calculated.stiffness >= -1.0e-8
    (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = mass_density,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        Sres_TP_J_mol_K = Stp,
        Gres_J_mol = Gres,
        lnphi = lnphi,
        converged = ok,
        eta = eta,
        pressure_residual_Pa = pressure_error,
        density_roots_mol_m3 = roots ./ (MOLAR_TO_NUMBER * c.c),
        message = ok ? "converged" : "density or property convergence check failed",
    )
end

function _bubble_failure(n, message)
    (
        P_Pa = NaN,
        y_vapor = fill(NaN, n),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        fugacity_residual = Inf,
        message = message,
    )
end

function _bubble_success(q)
    (
        P_Pa = q.P,
        y_vapor = q.y ./ sum(q.y),
        rho_liquid_mol_m3 = q.rhol,
        rho_vapor_mol_m3 = q.rhov,
        converged = true,
        fugacity_residual = maximum(abs.(q.r)),
        message = "converged nontrivial vapor-liquid equilibrium",
    )
end

function _fractions(u)
    if u >= 0
        e = exp(-u)
        [1 / (1 + e), e / (1 + e)]
    else
        e = exp(u)
        [e / (1 + e), 1 / (1 + e)]
    end
end

function _logsumexp(v)
    b = maximum(v)
    b + log(sum(exp.(v .- b)))
end

# Two logarithmic fugacity residuals, using density-based chemical
# potentials. This avoids cancellation in log(Z) for a low-pressure liquid.
function _equilibrium(T, x, p, cl, bl, lp, u)
    isfinite(lp) && isfinite(u) && abs(u) < 650 || return nothing
    P = exp(lp)
    isfinite(P) && P > 0 || return nothing
    el = _edge_eta(T, cl, P, bl, true)
    el === nothing && return nothing
    y = _fractions(u)
    cv = _context(T, y, p)
    bv = _branches(T, cv)
    ev = _edge_eta(T, cv, P, bv, false)
    ev === nothing && return nothing
    rhol = el / (MOLAR_TO_NUMBER * cl.c)
    rhov = ev / (MOLAR_TO_NUMBER * cv.c)
    rhol > rhov * (1 + 1.0e-7) || return nothing
    ml = _chemical(T, rhol, x, p, cl, P).mu
    mv = _chemical(T, rhov, y, p, cv, P).mu
    logrho = log(rhol / rhov)
    residual = [log(x[i]) - log(y[i]) + ml[i] - mv[i] + logrho for i in 1:2]
    all(isfinite, residual) || return nothing
    (
        P = P, y = y, rhol = rhol, rhov = rhov,
        r = residual, lp = lp, u = u, ml = ml, mv = mv,
    )
end

# Newton iteration in log pressure and log(y1/y2). Density solves are
# independently bracketed on stable branches at every trial point.
function _bubble_newton(T, x, p, cl, bl, lp0, u0, lplo, lphi)
    lp, u = lp0, u0
    for _ in 1:45
        q = _equilibrium(T, x, p, cl, bl, lp, u)
        q === nothing && return nothing
        maximum(abs.(q.r)) < 2.0e-9 && return q
        J = Matrix{Float64}(undef, 2, 2)
        h = 2.0e-5
        for k in 1:2
            plus = k == 1 ?
                _equilibrium(T, x, p, cl, bl, lp + h, u) :
                _equilibrium(T, x, p, cl, bl, lp, u + h)
            minus = k == 1 ?
                _equilibrium(T, x, p, cl, bl, lp - h, u) :
                _equilibrium(T, x, p, cl, bl, lp, u - h)
            if plus !== nothing && minus !== nothing
                J[:, k] = (plus.r .- minus.r) ./ (2 * h)
            elseif plus !== nothing
                J[:, k] = (plus.r .- q.r) ./ h
            elseif minus !== nothing
                J[:, k] = (q.r .- minus.r) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            J \ q.r
        catch err
            err isa SingularException || rethrow()
            return nothing
        end
        all(isfinite, step) || return nothing
        step ./= max(1.0, abs(step[1]) / 1.5, abs(step[2]) / 3.0)
        oldnorm = sum(abs2, q.r)
        accepted = false
        alpha = 1.0
        for _ in 1:20
            lpn, un = lp - alpha * step[1], u - alpha * step[2]
            if lplo < lpn < lphi && abs(un) < 650
                trial = _equilibrium(T, x, p, cl, bl, lpn, un)
                if trial !== nothing &&
                   sum(abs2, trial.r) < oldnorm * (1 - 1.0e-4 * alpha)
                    lp, u = lpn, un
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

# At fixed P, successive substitution determines the incipient vapor.
# Its remaining scalar residual is log(sum(x_i * phiL_i / phiV_i)).
function _bubble_at_pressure(T, x, p, cl, bl, lp, u0)
    P = exp(lp)
    el = _edge_eta(T, cl, P, bl, true)
    el === nothing && return nothing
    rhol = el / (MOLAR_TO_NUMBER * cl.c)
    ml = _chemical(T, rhol, x, p, cl, P).mu
    u = u0
    for _ in 1:100
        abs(u) < 650 || return nothing
        y = _fractions(u)
        cv = _context(T, y, p)
        ev = _edge_eta(T, cv, P, _branches(T, cv), false)
        ev === nothing && return nothing
        rhov = ev / (MOLAR_TO_NUMBER * cv.c)
        rhol > rhov * (1 + 1.0e-7) || return nothing
        mv = _chemical(T, rhov, y, p, cv, P).mu
        target = log(x[1] / x[2]) + ml[1] - ml[2] - mv[1] + mv[2]
        isfinite(target) || return nothing
        if abs(target - u) < 2.0e-10
            w = [log(x[i]) + ml[i] - mv[i] + log(rhol / rhov) for i in 1:2]
            f = _logsumexp(w)
            residual = w .- log.(y)
            return (
                P = P, y = y, rhol = rhol, rhov = rhov,
                r = residual, f = f, lp = lp, u = u,
            )
        end
        u += 0.65 * clamp(target - u, -6.0, 6.0)
    end
    nothing
end

function _bubble_bracket(T, x, p, cl, bl, left, right)
    signbit(left.f) != signbit(right.f) || return nothing
    lo, hi = left, right
    for _ in 1:65
        lp = (lo.lp + hi.lp) / 2
        u = (lo.u + hi.u) / 2
        q = _bubble_at_pressure(T, x, p, cl, bl, lp, u)
        q === nothing && return nothing
        maximum(abs.(q.r)) < 2.0e-9 && return q
        if signbit(q.f) == signbit(lo.f)
            lo = q
        else
            hi = q
        end
    end
    nothing
end

function _pure_at_pressure(T, c, branches, P)
    el = _edge_eta(T, c, P, branches, true)
    ev = _edge_eta(T, c, P, branches, false)
    (el === nothing || ev === nothing) && return nothing
    el > ev * (1 + 1.0e-7) || return nothing
    rhol = el / (MOLAR_TO_NUMBER * c.c)
    rhov = ev / (MOLAR_TO_NUMBER * c.c)
    zl = P / (R * T * rhol)
    zv = P / (R * T * rhov)
    f = _helmholtz(c, el) - _helmholtz(c, ev) + zl - zv + log(rhol / rhov)
    isfinite(f) || return nothing
    (
        P = P, y = [1.0], rhol = rhol, rhov = rhov,
        r = [f], f = f, lp = log(P),
    )
end

function _pure_saturation(T, p)
    c = _context(T, [1.0], p)
    branches = _branches(T, c)
    length(branches) >= 2 || return nothing
    pmin = max(0.0, last(branches).plo)
    pmax = min(first(branches).phi, last(branches).phi)
    pmax > pmin && pmax > 0 || return nothing
    low = pmin > 0 ? pmin * (1 + 1.0e-11) : pmax * exp(-80.0)
    high = pmax * (1 - 1.0e-11)
    low < high || return nothing
    previous = nothing
    for lp in range(log(low), log(high); length=90)
        current = _pure_at_pressure(T, c, branches, exp(lp))
        current === nothing && continue
        abs(current.f) < 1.0e-10 && return current
        if previous !== nothing && signbit(previous.f) != signbit(current.f)
            lo, hi = previous, current
            for _ in 1:85
                middle = _pure_at_pressure(T, c, branches, exp((lo.lp + hi.lp) / 2))
                middle === nothing && return nothing
                abs(middle.f) < 1.0e-10 && return middle
                if signbit(middle.f) == signbit(lo.f)
                    lo = middle
                else
                    hi = middle
                end
            end
            return nothing
        end
        previous = current
    end
    nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point obtained from equality of pressure and both
component fugacities. Positive, normalized vapor compositions are enforced
through logarithmic variables. Trivial identical-phase solutions are rejected.

Pure inputs and binary endpoint compositions use a pure saturation solve.
No nontrivial solution found within the physical density interval returns
converged=false, rather than a homogeneous state labelled as equilibrium.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    n = length(x)
    if n == 1 || any(iszero, x)
        i = argmax(x)
        pp = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
        q = _pure_saturation(T, pp)
        q === nothing &&
            return _bubble_failure(n, "no nontrivial pure-fluid saturation found")
        endpoint = (P=q.P, y=copy(x), rhol=q.rhol, rhov=q.rhov, r=q.r)
        return _bubble_success(endpoint)
    end

    cl = _context(T, x, p)
    bl = _branches(T, cl)
    isempty(bl) && return _bubble_failure(n, "no mechanically stable liquid branch")
    dense_branch = last(bl)
    scale = R * T / (MOLAR_TO_NUMBER * cl.c)
    low = dense_branch.plo > 0 ?
        dense_branch.plo * (1 + 1.0e-11) : scale * exp(-45.0)
    high = dense_branch.phi * (1 - 1.0e-11)
    isfinite(low) && isfinite(high) && 0 < low < high ||
        return _bubble_failure(n, "no positive-pressure liquid search interval")
    lplo, lphi = log(low), log(high)

    # A liquid's low-pressure component fugacities provide an EOS-derived
    # estimate of bubble pressure and vapor composition; no compound database
    # or empirical identification of the input system is involved.
    seed_pressure = max(scale * 1.0e-6, dense_branch.plo + scale * 1.0e-4, low)
    seed_pressure = min(seed_pressure, 0.5 * (low + high))
    el = _edge_eta(T, cl, seed_pressure, bl, true)
    el === nothing && return _bubble_failure(n, "cannot initialize liquid density")
    rhol = el / (MOLAR_TO_NUMBER * cl.c)
    mu = _chemical(T, rhol, x, p, cl, seed_pressure).mu
    lf = [log(x[i]) + mu[i] + log(rhol * R * T) for i in 1:2]
    all(isfinite, lf) || return _bubble_failure(n, "nonfinite liquid fugacity estimate")
    lp0 = clamp(_logsumexp(lf), lplo + 1.0e-8, lphi - 1.0e-8)
    u0 = clamp(lf[1] - lf[2], -600.0, 600.0)

    for offset in (0.0, -0.8, 0.8)
        lp = clamp(lp0 + offset, lplo + 1.0e-8, lphi - 1.0e-8)
        q = _bubble_newton(T, x, p, cl, bl, lp, u0, lplo, lphi)
        q !== nothing && return _bubble_success(q)
    end

    # Bracketed scalar fallback, with continuation of vapor composition.
    loggrid = collect(range(lplo, lphi; length=81))
    for offset in (-4.0, -3.0, -2.0, -1.5, -1.0, -0.75, -0.5,
                   -0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0)
        lp = lp0 + offset
        lplo < lp < lphi && push!(loggrid, lp)
    end
    sort!(loggrid)
    unique!(loggrid)
    previous = nothing
    useed = u0
    for lp in loggrid
        current = _bubble_at_pressure(T, x, p, cl, bl, lp, useed)
        if current === nothing && useed != u0
            current = _bubble_at_pressure(T, x, p, cl, bl, lp, u0)
        end
        if current !== nothing
            maximum(abs.(current.r)) < 2.0e-9 && return _bubble_success(current)
            if previous !== nothing && signbit(previous.f) != signbit(current.f)
                q = _bubble_bracket(T, x, p, cl, bl, previous, current)
                q !== nothing && return _bubble_success(q)
            end
            previous = current
            useed = current.u
        elseif previous !== nothing && previous.f > 0
            # The vapor branch can disappear shortly above a near-critical
            # bubble point. Refine that boundary before abandoning a bracket.
            left = previous
            upper_lp = lp
            for _ in 1:16
                midlp = (left.lp + upper_lp) / 2
                mid = _bubble_at_pressure(T, x, p, cl, bl, midlp, left.u)
                if mid === nothing
                    upper_lp = midlp
                elseif maximum(abs.(mid.r)) < 2.0e-9
                    return _bubble_success(mid)
                elseif signbit(mid.f) != signbit(left.f)
                    q = _bubble_bracket(T, x, p, cl, bl, left, mid)
                    q !== nothing && return _bubble_success(q)
                    break
                else
                    left = mid
                end
            end
            previous = nothing
        else
            previous = nothing
        end
    end
    _bubble_failure(n, "no converged nontrivial vapor-liquid bubble point found")
end

end