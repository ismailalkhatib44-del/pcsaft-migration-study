module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, NA, KB

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const NUMBER_CONVERSION = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-8

# Gross and Sadowski (2001), Table 1, in ascending polynomial order.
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

# A scalar forward derivative. Only elementary operations used by the
# Helmholtz model are needed. This avoids finite differences for thermodynamic
# temperature and composition derivatives and needs no external AD package.
struct Differential <: Number
    value::Float64
    derivative::Float64
end

Base.zero(::Type{Differential}) = Differential(0.0, 0.0)
Base.zero(::Differential) = zero(Differential)
Base.one(::Type{Differential}) = Differential(1.0, 0.0)
Base.one(::Differential) = one(Differential)

Base.:+(a::Differential, b::Differential) =
    Differential(a.value + b.value, a.derivative + b.derivative)
Base.:+(a::Differential, b::Real) =
    Differential(a.value + b, a.derivative)
Base.:+(a::Real, b::Differential) = b + a

Base.:-(a::Differential) = Differential(-a.value, -a.derivative)
Base.:-(a::Differential, b::Differential) =
    Differential(a.value - b.value, a.derivative - b.derivative)
Base.:-(a::Differential, b::Real) =
    Differential(a.value - b, a.derivative)
Base.:-(a::Real, b::Differential) =
    Differential(a - b.value, -b.derivative)

Base.:*(a::Differential, b::Differential) =
    Differential(a.value * b.value,
                 a.derivative * b.value + a.value * b.derivative)
Base.:*(a::Differential, b::Real) =
    Differential(a.value * b, a.derivative * b)
Base.:*(a::Real, b::Differential) = b * a

Base.:/(a::Differential, b::Differential) =
    Differential(a.value / b.value,
                 (a.derivative - (a.value / b.value) * b.derivative) / b.value)
Base.:/(a::Differential, b::Real) =
    Differential(a.value / b, a.derivative / b)
Base.:/(a::Real, b::Differential) =
    Differential(a / b.value, -(a / b.value) * b.derivative / b.value)

function Base.:^(a::Differential, p::Integer)
    p == 0 && return one(Differential)
    return Differential(a.value^p, p * a.value^(p - 1) * a.derivative)
end

Base.exp(a::Differential) =
    Differential(exp(a.value), exp(a.value) * a.derivative)
Base.log(a::Differential) =
    Differential(log(a.value), a.derivative / a.value)
Base.log1p(a::Differential) =
    Differential(log1p(a.value), a.derivative / (1.0 + a.value))
Base.sqrt(a::Differential) =
    Differential(sqrt(a.value), a.derivative / (2.0 * sqrt(a.value)))

function _scalar(v, name; positive=true, nonnegative=false)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    f = Float64(v)
    isfinite(f) || throw(ArgumentError("$name must be finite"))
    if positive
        f > 0.0 || throw(ArgumentError("$name must be positive"))
    elseif nonnegative
        f >= 0.0 || throw(ArgumentError("$name must be nonnegative"))
    end
    return f
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _parameters(x, m, sigma, epsilon, kij)
    X = _vector(x, "x")
    M = _vector(m, "m")
    S = _vector(sigma, "sigma_A")
    E = _vector(epsilon, "epsilon_K")
    n = length(X)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(M) == n && length(S) == n && length(E) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(t -> 0.0 <= t <= 1.0, X) ||
        throw(ArgumentError("mole fractions must lie in [0, 1]"))
    sx = sum(X)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    X ./= sx
    all(t -> t > 0.0, M) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(t -> t > 0.0, S) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(t -> t >= 0.0, E) ||
        throw(ArgumentError("segment energies must be nonnegative"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    K = Float64.(Matrix(kij))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        K[i, i] = 0.0
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * K[i, j] + 0.5 * K[j, i]
            K[i, j] = v
            K[j, i] = v
        end
    end
    return X, M, S, E, K
end

function _masses(masses, n)
    W = _vector(masses, "molar_mass_g_mol")
    length(W) == n || throw(ArgumentError("molar masses have incorrect length"))
    all(t -> t > 0.0, W) ||
        throw(ArgumentError("molar masses must be positive"))
    return W
end

function _moment(x, m, d, power)
    total = 0.0
    for i in eachindex(x)
        total = total + x[i] * m[i] * d[i]^power
    end
    return total
end

# Temperature/composition quantities shared by all density evaluations.
# The same function operates on ordinary numbers and forward derivatives.
function _context(T, x, m, sigma, epsilon, kij)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in eachindex(x)]
    q0 = _moment(x, m, d, 0)
    q1 = _moment(x, m, d, 1)
    q2 = _moment(x, m, d, 2)
    q3 = _moment(x, m, d, 3)
    mb = q0
    r = (mb - 1.0) / mb
    t = (mb - 2.0) / mb
    a = ntuple(j -> A0[j] + r * A1[j] + r * t * A2[j], 7)
    b = ntuple(j -> B0[j] + r * B1[j] + r * t * B2[j], 7)

    energy1 = 0.0
    energy2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sij = 0.5 * sigma[i] + 0.5 * sigma[j]
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
        factor = x[i] * x[j] * m[i] * m[j] * sij^3
        energy1 = energy1 + factor * (eij / T)
        energy2 = energy2 + factor * (eij / T)^2
    end
    return (x=x, m=m, d=d, mb=mb, q0=q0, q1=q1, q2=q2, q3=q3,
            a=a, b=b, energy1=energy1, energy2=energy2)
end

function _composition_context(T, x, m, sigma, epsilon, kij)
    length(x) == 1 && return nothing
    xd = [Differential(x[1], 1.0), Differential(x[2], -1.0)]
    return _context(T, xd, m, sigma, epsilon, kij)
end

function _polynomial(coefficients, eta)
    v = coefficients[7]
    for j in 6:-1:1
        v = v * eta + coefficients[j]
    end
    return v
end

# d(eta I)/deta; coefficient j belongs to power j-1.
function _eta_polynomial_derivative(coefficients, eta)
    v = 7.0 * coefficients[7]
    for j in 6:-1:1
        v = v * eta + j * coefficients[j]
    end
    return v
end

# Fundamental Helmholtz model and its analytic density derivative.
# n is molecular number density in inverse cubic angstroms.
function _core(n, c)
    scale = (pi / 6.0) * n
    eta = scale * c.q3
    z2 = scale * c.q2
    s = 1.0 - eta

    # Algebraic moment-ratio form of BMCSL, avoiding divisions by density.
    ratio1 = c.q1 * c.q2 / (c.q0 * c.q3)
    ratio2 = c.q2^3 / (c.q0 * c.q3^2)
    ahs = 3.0 * ratio1 * eta / s +
          ratio2 * eta / s^2 +
          (ratio2 - 1.0) * log1p(-eta)
    zhs = eta / s + 3.0 * ratio1 * eta / s^2 +
          ratio2 * (3.0 - eta) * eta^2 / s^3

    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.x)
        h = 0.5 * c.d[i]
        gminus = eta / s + h * 3.0 * z2 / s^2 +
                 h^2 * 2.0 * z2^2 / s^3
        g = 1.0 + gminus
        ndg = eta / s^2 +
              h * (3.0 * z2 / s^2 + 6.0 * z2 * eta / s^3) +
              h^2 * (4.0 * z2^2 / s^3 + 6.0 * z2^2 * eta / s^4)
        chain = c.x[i] * (c.m[i] - 1.0)
        ahc = ahc - chain * log1p(gminus)
        zhc = zhc - chain * ndg / g
    end

    c1 = 1.0 / (1.0 +
         c.mb * (8.0 * eta - 2.0 * eta^2) / s^4 +
         (1.0 - c.mb) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (s^2 * (2.0 - eta)^2))
    c2 = -c1^2 * (
         c.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / s^5 +
         (1.0 - c.mb) *
         (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (s^3 * (2.0 - eta)^3))
    i1 = _polynomial(c.a, eta)
    i2 = _polynomial(c.b, eta)
    j1 = _eta_polynomial_derivative(c.a, eta)
    j2 = _eta_polynomial_derivative(c.b, eta)

    adisp = -2.0 * pi * n * i1 * c.energy1 -
            pi * n * c.mb * c1 * i2 * c.energy2
    zdisp = -2.0 * pi * n * j1 * c.energy1 -
            pi * n * c.mb * (c1 * j2 + c2 * eta * i2) * c.energy2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta,
            a_hc=ahc, a_disp=adisp, Z_hc=zhc, Z_disp=zdisp)
end

_at_eta(eta, c) = _core(eta / ((pi / 6.0) * c.q3), c)
_packing_conversion(c) = (pi / 6.0) * c.q3 * NUMBER_CONVERSION

function _eta_pressure_slope(eta, c)
    z = _at_eta(Differential(eta, 1.0), c).Z
    return z.value + eta * z.derivative
end

function _density_pressure_slope(n, c)
    z = _core(Differential(n, 1.0), c).Z
    return z.value + n * z.derivative
end

# For a normalized binary, da/dx along (1,-1) equals mu1-mu2.
# Combining this with sum(x_i mu_i)=a+Z-1 yields both residual
# chemical potentials without enforcing an artificial independent-x constraint.
function _chemical(n, c, cx)
    v = _core(n, c)
    base = v.a + v.Z - 1.0
    if length(c.x) == 1
        mu = (base,)
    else
        tangent = _core(n, cx).a.derivative
        mu = (base + c.x[2] * tangent, base - c.x[1] * tangent)
    end
    return (a=v.a, Z=v.Z, eta=v.eta, mu=mu)
end

function _bisect(f, left, right; ftol=0.0, maxiter=110)
    a, b = left, right
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ErrorException("nonfinite root bracket"))
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ErrorException("root is not bracketed"))
    best = abs(fa) < abs(fb) ? a : b
    bestf = min(abs(fa), abs(fb))
    for iteration in 1:maxiter
        mid = a + 0.5 * (b - a)
        (mid == a || mid == b) && return best
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root residual"))
        if abs(fm) < bestf
            best, bestf = mid, abs(fm)
        end
        (fm == 0.0 || abs(fm) <= ftol) && return mid
        if signbit(fa) != signbit(fm)
            b, fb = mid, fm
        else
            a, fa = mid, fm
        end
    end
    return best
end

# Spinodals partition pressure into monotone intervals. Bracketing within
# these intervals finds both dilute and dense roots without unconstrained
# Newton steps crossing into another phase.
function _spinodals(c)
    grid = vcat([0.0],
                exp.(range(log(1.0e-13), log(0.02), length=96)),
                collect(range(0.02, ETA_MAX, length=641))[2:end])
    extrema = Float64[]
    previous = grid[1]
    dp_previous = _eta_pressure_slope(previous, c)
    for current in grid[2:end]
        dp_current = _eta_pressure_slope(current, c)
        if isfinite(dp_previous) && isfinite(dp_current)
            if dp_current == 0.0
                push!(extrema, current)
            elseif dp_previous != 0.0 &&
                   signbit(dp_previous) != signbit(dp_current)
                root = _bisect(t -> _eta_pressure_slope(t, c),
                               previous, current; ftol=1.0e-12)
                if isempty(extrema) || abs(root - extrema[end]) > 1.0e-10
                    push!(extrema, root)
                end
            end
        end
        previous, dp_previous = current, dp_current
    end
    return extrema
end

function _density_roots(T, P, c)
    packing = _packing_conversion(c)
    target = P * packing / (R * T)
    isfinite(target) && target > 0.0 || return Float64[]
    bounds = vcat([0.0], _spinodals(c), [ETA_MAX])
    roots = Float64[]
    f(eta) = eta * _at_eta(eta, c).Z - target
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        _eta_pressure_slope(0.5 * (lo + hi), c) > 0.0 || continue
        fl, fh = f(lo), f(hi)
        isfinite(fl) && isfinite(fh) || continue
        fl <= 0.0 && fh >= 0.0 || continue

        # A relative bracket for extremely dilute vapor roots.
        if lo == 0.0 && target < 1.0e-4
            small_hi = min(hi, 2.0 * target)
            while small_hi < hi && f(small_hi) < 0.0
                small_hi = min(hi, 2.0 * small_hi)
            end
            hi = small_hi
        end
        eta = _bisect(f, lo, hi;
                      ftol=max(1.0e-15 * target, 1.0e-19),
                      maxiter=110)
        z = _at_eta(eta, c).Z
        if eta > 0.0 && z > 0.0 && _eta_pressure_slope(eta, c) > 0.0
            if isempty(roots) || abs(eta - roots[end]) > 1.0e-10
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _failed_state(P, n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), phi=fill(NaN, n),
            mu_res_over_RT=fill(NaN, n), P_Pa=P, eta=NaN,
            pressure_residual=NaN, mechanically_stable=false,
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at fixed molar density.
External units are K, mol/m³, Pa, and J/mol; sigma_A is in angstroms.
Zero density returns the exact ideal-gas limit. Negative EOS pressure and
mechanical instability are reported as properties of the specified density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K")
    rho = _scalar(rho_mol_m3, "rho_mol_m3";
                  positive=false, nonnegative=true)
    X, M, S, E, K = _parameters(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, X, M, S, E, K)
    n = rho * NUMBER_CONVERSION
    eta = n * (pi / 6.0) * c.q3
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "density exceeds the allowed segment packing range"))
    v = _core(n, c)
    P = rho * R * T * v.Z
    A = R * T * v.a
    ok = isfinite(P) && isfinite(v.Z) && isfinite(A)
    slope = ok ? _density_pressure_slope(n, c) : NaN
    return (P_Pa=P, Z=v.Z, Ares_J_mol=A, eta=eta,
            mechanically_stable=isfinite(slope) && slope > 0.0,
            converged=ok,
            message=ok ? "EOS evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. phase is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the smallest Gibbs energy among homogeneous roots at this
composition; this is not a mixture phase-split stability calculation.

Sres_J_mol_K uses the fixed-density (T,rho) residual entropy convention
of the supplied public reference. Sres_PT_J_mol_K additionally provides
the entropy relative to an ideal gas at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _scalar(T_K, "T_K")
    P = _scalar(P_Pa, "P_Pa")
    X, M, S, E, K = _parameters(x, m, sigma_A, epsilon_K, kij)
    W = _masses(molar_mass_g_mol, length(X))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    c = _context(T, X, M, S, E, K)
    roots = _density_roots(T, P, c)
    isempty(roots) &&
        return _failed_state(P, length(X), "no mechanically stable density root found")

    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        energies = map(roots) do r
            v = _at_eta(r, c)
            v.a + v.Z - 1.0 - log(v.Z)
        end
        roots[argmin(energies)]
    end

    rho = eta / _packing_conversion(c)
    n = rho * NUMBER_CONVERSION
    cx = _composition_context(T, X, M, S, E, K)
    chem = _chemical(n, c, cx)
    Z = chem.Z
    Pcalc = rho * R * T * Z
    residual = (Pcalc - P) / P
    if !(isfinite(Z) && Z > 0.0 &&
         abs(residual) <= 1.0e-8 + 1.0e-3 / P)
        return _failed_state(P, length(X), "density root did not meet pressure tolerance")
    end

    ct = _context(Differential(T, 1.0), X, M, S, E, K)
    at = _core(n, ct).a.derivative
    a = chem.a
    A = R * T * a
    H = R * T * (-T * at + Z - 1.0)
    entropy_rho = -R * (a + T * at)
    entropy_PT = entropy_rho + R * log(Z)
    G = R * T * (a + Z - 1.0 - log(Z))
    mu = collect(chem.mu)
    lnphi = mu .- log(Z)
    phi = exp.(lnphi)
    massdensity = rho * sum(X .* W) / 1000.0

    finite_result = all(isfinite, (rho, Z, A, H, entropy_rho, entropy_PT, G)) &&
                    all(isfinite, lnphi) && all(isfinite, phi)
    if !finite_result
        return _failed_state(P, length(X), "nonfinite thermodynamic property")
    end
    return (rho_mol_m3=rho, rho_mass_kg_m3=massdensity, Z=Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=entropy_rho,
            Sres_PT_J_mol_K=entropy_PT, Gres_J_mol=G,
            lnphi=lnphi, phi=phi, mu_res_over_RT=mu,
            P_Pa=Pcalc, eta=eta, pressure_residual=residual,
            mechanically_stable=true, density_root_count=length(roots),
            converged=true, message="converged")
end

function _sigmoid(u)
    if u >= 0.0
        return 1.0 / (1.0 + exp(-u))
    else
        e = exp(u)
        return e / (1.0 + e)
    end
end

_logit(x) = log(x) - log1p(-x)

function _bubble_problem(T, x, m, sigma, epsilon, kij)
    c = _context(T, x, m, sigma, epsilon, kij)
    cx = _composition_context(T, x, m, sigma, epsilon, kij)
    return (T=T, x=x, m=m, sigma=sigma, epsilon=epsilon, kij=kij,
            liquid=c, liquid_x=cx, count=length(x))
end

# Coexistence is solved in density coordinates, so trial liquid pressures
# may cross zero without taking a logarithm of pressure or Z.
# Equality of log(x_i n) + mu_i^res/kT is equivalent to fugacity equality
# once the two pressures are equal.
function _bubble_trial(u, problem)
    all(isfinite, u) || return nothing
    etaL = ETA_MAX * _sigmoid(u[1])
    etaV = ETA_MAX * _sigmoid(u[2])
    etaL > 0.0 && etaV > 0.0 || return nothing

    y = if problem.count == 1
        [1.0]
    else
        y1 = _sigmoid(u[3])
        0.0 < y1 < 1.0 || return nothing
        [y1, 1.0 - y1]
    end
    cv = _context(problem.T, y, problem.m, problem.sigma,
                  problem.epsilon, problem.kij)
    cvx = _composition_context(problem.T, y, problem.m, problem.sigma,
                               problem.epsilon, problem.kij)
    nL = etaL / ((pi / 6.0) * problem.liquid.q3)
    nV = etaV / ((pi / 6.0) * cv.q3)

    # Prevent the homogeneous, zero-density-gap solution.
    nL > 1.001 * nV || return nothing
    _density_pressure_slope(nL, problem.liquid) > 0.0 || return nothing
    _density_pressure_slope(nV, cv) > 0.0 || return nothing

    l = _chemical(nL, problem.liquid, problem.liquid_x)
    v = _chemical(nV, cv, cvx)
    all(isfinite, (l.a, l.Z, v.a, v.Z)) || return nothing
    all(isfinite, l.mu) && all(isfinite, v.mu) || return nothing

    nZL, nZV = nL * l.Z, nV * v.Z
    scale = max(abs(nZV), 0.02 * (nL + nV))
    F = Vector{Float64}(undef, problem.count + 1)
    F[1] = (nZL - nZV) / scale
    for i in 1:problem.count
        F[i + 1] = log(problem.x[i]) - log(y[i]) +
                   log(nL) - log(nV) + l.mu[i] - v.mu[i]
    end
    all(isfinite, F) || return nothing
    rhoL = nL / NUMBER_CONVERSION
    rhoV = nV / NUMBER_CONVERSION
    PL = R * problem.T * rhoL * l.Z
    PV = R * problem.T * rhoV * v.Z
    return (F=F, P_L=PL, P_V=PV, y=y,
            eta_L=etaL, eta_V=etaV, rho_L=rhoL, rho_V=rhoV)
end

function _bubble_start(problem, etaL, etaV, y1=0.5)
    if problem.count == 1
        return [_logit(etaL / ETA_MAX), _logit(etaV / ETA_MAX)]
    else
        return [_logit(etaL / ETA_MAX), _logit(etaV / ETA_MAX), _logit(y1)]
    end
end

# Newton with a residual-decreasing line search. If the Newton direction
# is ineffective, regularized normal equations provide a descent direction.
# Finite differences here apply only to the numerical coexistence solver.
function _solve_bubble_start(problem, initial; maxiter=100)
    u = copy(initial)
    trial = _bubble_trial(u, problem)
    trial === nothing && return nothing
    for iteration in 1:maxiter
        F = trial.F
        if norm(F, Inf) < 2.0e-9
            if trial.P_L > 0.0 && trial.P_V > 0.0 &&
               abs(trial.P_L / trial.P_V - 1.0) < 1.0e-7 &&
               maximum(abs.(F[2:end])) < 2.0e-8
                return (trial=trial, iterations=iteration)
            end
        end

        dimension = length(u)
        J = Matrix{Float64}(undef, dimension, dimension)
        for j in 1:dimension
            h = 2.0e-5
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            tp = _bubble_trial(up, problem)
            tm = _bubble_trial(um, problem)
            if tp !== nothing && tm !== nothing
                J[:, j] = (tp.F - tm.F) / (2.0 * h)
            elseif tp !== nothing
                J[:, j] = (tp.F - F) / h
            elseif tm !== nothing
                J[:, j] = (F - tm.F) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        newton = try
            -(J \ F)
        catch
            fill(NaN, dimension)
        end

        accepted = false
        oldcost = dot(F, F)
        for attempt in 0:6
            step = if attempt == 0
                newton
            else
                damping = 10.0^(2 * attempt - 8)
                try
                    -((J' * J + damping * I) \ (J' * F))
                catch
                    fill(NaN, dimension)
                end
            end
            all(isfinite, step) || continue
            largest = norm(step, Inf)
            largest > 2.5 && (step = step * (2.5 / largest))

            alpha = 1.0
            for backtrack in 1:22
                nextu = u + alpha * step
                candidate = _bubble_trial(nextu, problem)
                if candidate !== nothing &&
                   dot(candidate.F, candidate.F) < oldcost * (1.0 - 1.0e-4 * alpha)
                    u, trial = nextu, candidate
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            pressure_residual_liquid=NaN, pressure_residual_vapor=NaN,
            fugacity_residual=fill(NaN, n), converged=false,
            message=message)
end

function _verified_bubble(problem, solution)
    t = solution.trial
    P = 0.5 * (t.P_L + t.P_V)
    isfinite(P) && P > 0.0 || return nothing
    rootsL = _density_roots(problem.T, P, problem.liquid)
    cv = _context(problem.T, t.y, problem.m, problem.sigma,
                  problem.epsilon, problem.kij)
    rootsV = _density_roots(problem.T, P, cv)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing

    # Require the requested liquid and vapor branches, not merely two
    # mechanically stable solutions of the chemical-potential equations.
    abs(last(rootsL) - t.eta_L) <= 1.0e-5 * max(t.eta_L, 1.0e-8) ||
        return nothing
    abs(first(rootsV) - t.eta_V) <= 1.0e-5 * max(t.eta_V, 1.0e-8) ||
        return nothing
    t.rho_L > 1.001 * t.rho_V || return nothing
    relL, relV = (t.P_L - P) / P, (t.P_V - P) / P
    max(abs(relL), abs(relV)) < 1.0e-7 || return nothing
    return (P_Pa=P, y_vapor=copy(t.y),
            rho_liquid_mol_m3=t.rho_L, rho_vapor_mol_m3=t.rho_V,
            pressure_residual_liquid=relL, pressure_residual_vapor=relV,
            fugacity_residual=copy(t.F[2:end]),
            iterations=solution.iterations, converged=true,
            message="converged")
end

function _coexistence(T, x, m, sigma, epsilon, kij)
    problem = _bubble_problem(T, x, m, sigma, epsilon, kij)
    starts = Vector{Vector{Float64}}()

    # Estimate vapor activities from a dense liquid at almost zero pressure.
    # This is an EOS-derived initialization, not a component correlation.
    packing = _packing_conversion(problem.liquid)
    Psmall = R * T / packing * 1.0e-8
    if isfinite(Psmall) && Psmall > 0.0
        roots = _density_roots(T, Psmall, problem.liquid)
        if length(roots) >= 2
            etaL = last(roots)
            nL = etaL / ((pi / 6.0) * problem.liquid.q3)
            chem = _chemical(nL, problem.liquid, problem.liquid_x)
            logweights = [log(x[i]) + chem.mu[i] for i in eachindex(x)]
            offset = maximum(logweights)
            if isfinite(offset)
                weights = exp.(logweights .- offset)
                total = sum(weights)
                y = weights ./ total
                cv = _context(T, y, m, sigma, epsilon, kij)
                logetaV = log(nL) + offset + log(total) +
                          log((pi / 6.0) * cv.q3)
                etaV = exp(clamp(logetaV, log(1.0e-10), log(0.15)))
                seed_y = length(x) == 1 ? 0.5 : clamp(y[1], 1.0e-6, 1.0 - 1.0e-6)
                push!(starts, _bubble_start(problem, etaL, etaV, seed_y))
            end
        end
    end

    if length(x) == 1
        for etaL in (0.45, 0.55, 0.35), etaV in (0.005, 0.03, 0.09)
            push!(starts, _bubble_start(problem, etaL, etaV))
        end
    else
        # Both volatility orders are covered. Parameter-based ordering only
        # prioritizes attempts; it never enters the EOS or result.
        yseeds = m[1] * epsilon[1] <= m[2] * epsilon[2] ?
                 (0.95, 0.70, 0.30, 0.05) : (0.05, 0.30, 0.70, 0.95)
        for etaL in (0.45, 0.55, 0.35), etaV in (0.005, 0.03, 0.09), y1 in yseeds
            push!(starts, _bubble_start(problem, etaL, etaV, y1))
        end
    end

    for initial in starts
        solution = _solve_bubble_start(problem, initial)
        solution === nothing && continue
        result = _verified_bubble(problem, solution)
        result !== nothing && return result
    end
    return _failed_bubble(length(x),
        "no distinct liquid-vapor coexistence solution found")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point by equating pressure and both
component fugacities. Returns pressure, normalized vapor composition,
and both molar densities. Pure endpoints use a pure-fluid saturation solve.

Unsuccessful or unresolved near-critical calculations return converged=false.
The numerical solver requires a liquid/vapor density ratio greater than 1.001.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _scalar(T_K, "T_K")
    X, M, S, E, K = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(X))
    if length(X) == 2 && any(t -> t == 0.0, X)
        active = X[1] > 0.0 ? 1 : 2
        result = _coexistence(T, [1.0], [M[active]], [S[active]],
                              [E[active]], zeros(1, 1))
        y = result.converged ? copy(X) : fill(NaN, 2)
        fugacity = result.converged ? [NaN, NaN] : fill(NaN, 2)
        if result.converged
            fugacity[active] = result.fugacity_residual[1]
        end
        return merge(result, (y_vapor=y, fugacity_residual=fugacity))
    end
    return _coexistence(T, X, M, S, E, K)
end

end # module TitanPCSAFT