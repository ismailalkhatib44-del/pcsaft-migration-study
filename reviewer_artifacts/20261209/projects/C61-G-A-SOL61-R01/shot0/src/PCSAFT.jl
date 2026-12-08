module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-10

# Gross's full precision constants. Each row is (coefficient 0, 1, 2).
const A_COEFF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const B_COEFF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675)
)

# Local forward differentiation; no external AD dependency.
# D1 carries temperature and independent composition derivatives.
struct D1
    v::Float64
    d::Vector{Float64}
end

Base.:+(a::D1, b::D1) = D1(a.v + b.v, a.d + b.d)
Base.:+(a::D1, b::Real) = D1(a.v + Float64(b), a.d)
Base.:+(a::Real, b::D1) = b + a
Base.:-(a::D1) = D1(-a.v, -a.d)
Base.:-(a::D1, b::D1) = a + (-b)
Base.:-(a::D1, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::D1) = a + (-b)
Base.:*(a::D1, b::D1) = D1(a.v * b.v, b.v .* a.d + a.v .* b.d)
Base.:*(a::D1, b::Real) = D1(a.v * Float64(b), Float64(b) .* a.d)
Base.:*(a::Real, b::D1) = b * a
function Base.inv(a::D1)
    u = inv(a.v)
    return D1(u, (-u^2) .* a.d)
end
Base.:/(a::D1, b::D1) = a * inv(b)
Base.:/(a::D1, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::D1) = a * inv(b)
function Base.:^(a::D1, n::Integer)
    n == 0 && return D1(1.0, zeros(length(a.d)))
    n == 1 && return a
    return D1(a.v^n, (n * a.v^(n - 1)) .* a.d)
end
function Base.exp(a::D1)
    u = exp(a.v)
    return D1(u, u .* a.d)
end
Base.log(a::D1) = D1(log(a.v), a.d ./ a.v)
Base.log1p(a::D1) = D1(log1p(a.v), a.d ./ (1.0 + a.v))

# J2 carries the first two packing-fraction derivatives.
struct J2
    v::Float64
    d::Float64
    dd::Float64
end

Base.:+(a::J2, b::J2) = J2(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::J2, b::Real) = J2(a.v + Float64(b), a.d, a.dd)
Base.:+(a::Real, b::J2) = b + a
Base.:-(a::J2) = J2(-a.v, -a.d, -a.dd)
Base.:-(a::J2, b::J2) = a + (-b)
Base.:-(a::J2, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::J2) = a + (-b)
Base.:*(a::J2, b::J2) = J2(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd
)
Base.:*(a::J2, b::Real) = J2(
    a.v * Float64(b), a.d * Float64(b), a.dd * Float64(b)
)
Base.:*(a::Real, b::J2) = b * a
function Base.inv(a::J2)
    u = inv(a.v)
    return J2(u, -a.d * u^2, 2.0 * a.d^2 * u^3 - a.dd * u^2)
end
Base.:/(a::J2, b::J2) = a * inv(b)
Base.:/(a::J2, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::J2) = a * inv(b)
function Base.:^(a::J2, n::Integer)
    n == 0 && return J2(1.0, 0.0, 0.0)
    n == 1 && return a
    return J2(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd + n * (n - 1) * a.v^(n - 2) * a.d^2
    )
end
Base.log(a::J2) = J2(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
function Base.log1p(a::J2)
    u = 1.0 + a.v
    return J2(log1p(a.v), a.d / u, a.dd / u - (a.d / u)^2)
end

function _seed(v, i, n)
    d = zeros(n)
    d[i] = 1.0
    return D1(Float64(v), d)
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(a -> a isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = Float64[Float64(z) for z in v]
    all(isfinite, a) || throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(v)
    (isfinite(z) && z > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _inputs(T, x, m, sigma, epsilon, kij; P=nothing, M=nothing)
    temperature = _positive(T, "temperature")
    composition = _vector(x, "composition")
    segments = _vector(m, "m")
    diameter = _vector(sigma, "sigma_A")
    energy = _vector(epsilon, "epsilon_K")
    n = length(segments)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    (length(composition) == n && length(diameter) == n && length(energy) == n) ||
        throw(ArgumentError("all component vectors must have equal lengths"))
    all(z -> z > 0.0, segments) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, diameter) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z >= 0.0, energy) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    all(z -> z >= 0.0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(composition)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= sx
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(a -> a isa Real, kij) || throw(ArgumentError("kij must be real"))
    interaction = Matrix{Float64}(kij)
    all(isfinite, interaction) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(interaction[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        interaction[i, i] = 0.0
        for j in (i + 1):n
            abs(interaction[i, j] - interaction[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            z = 0.5 * (interaction[i, j] + interaction[j, i])
            interaction[i, j] = z
            interaction[j, i] = z
        end
    end
    mass = M === nothing ? nothing : _vector(M, "molar_mass_g_mol")
    if mass !== nothing
        length(mass) == n || throw(ArgumentError("molar mass length mismatch"))
        all(z -> z > 0.0, mass) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    pressure = P === nothing ? nothing : _positive(P, "pressure")
    return (
        T=temperature, x=composition, m=segments, sigma=diameter,
        epsilon=energy, kij=interaction, M=mass, P=pressure
    )
end

# This preparation is also used with D1 inputs. Composition derivatives are
# intentionally unconstrained; normalization is performed only at the API.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T)) for i in 1:n]
    moments = [sum(x[i] * m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mbar = moments[1]
    q3 = (pi / 6.0) * moments[4]
    hs1 = moments[2] * moments[3] / (moments[1] * moments[4])
    hs2 = moments[3]^3 / (moments[1] * moments[4]^2)
    contact = [0.5 * d[i] * moments[3] / moments[4] for i in 1:n]
    chain = [x[i] * (m[i] - 1.0) for i in 1:n]
    f = (mbar - 1.0) / mbar
    g = f * (mbar - 2.0) / mbar
    a = [A_COEFF[j][1] + f * A_COEFF[j][2] + g * A_COEFF[j][3] for j in 1:7]
    b = [B_COEFF[j][1] + f * B_COEFF[j][2] + g * B_COEFF[j][3] for j in 1:7]
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        order1 = order1 + w * eij
        order2 = order2 + w * eij^2
    end
    return (
        T=T, x=x, m=m, sigma=sigma, epsilon=epsilon, kij=kij,
        q3=q3, c=q3 * NUMBER_DENSITY_FACTOR, mbar=mbar,
        hs1=hs1, hs2=hs2, contact=contact, chain=chain, a=a, b=b,
        disp1=-2.0 * pi * order1 / q3,
        disp2=-pi * mbar * order2 / q3
    )
end

function _poly(coeff, z)
    s = coeff[end]
    for j in (length(coeff) - 1):-1:1
        s = s * z + coeff[j]
    end
    return s
end

# Reduced residual Helmholtz energy Ares/(n R T).
# Ratios of density-independent moments avoid 0/0 at zero density.
function _helmholtz(eta, c)
    u = 1.0 - eta
    lu = log1p(-eta)
    ahs = 3.0 * c.hs1 * eta / u +
          c.hs2 * eta / u^2 + (c.hs2 - 1.0) * lu
    ahc = c.mbar * ahs
    for i in eachindex(c.chain)
        v = c.contact[i]
        numerator_minus_one =
            (3.0 * v - 2.0) * eta + (1.0 - 3.0 * v + 2.0 * v^2) * eta^2
        logg = log1p(numerator_minus_one) - 3.0 * lu
        ahc = ahc - c.chain[i] * logg
    end
    # The inverse implements the documented correction to Appendix A.11.
    C1 = inv(
        1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - c.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )
    dispersion = eta * (
        c.disp1 * _poly(c.a, eta) + c.disp2 * C1 * _poly(c.b, eta)
    )
    return ahc + dispersion
end

function _pressure_eta(c, eta)
    a = _helmholtz(J2(eta, 1.0, 0.0), c)
    Z = 1.0 + eta * a.d
    scale = R * c.T / c.c
    slope_reduced = 1.0 + 2.0 * eta * a.d + eta^2 * a.dd
    return (
        P=scale * eta * Z, Z=Z, a=a.v,
        slope=scale * slope_reduced, slope_reduced=slope_reduced
    )
end

const SCAN_ETA = sort!(unique(vcat(
    [0.0],
    exp.(range(log(1.0e-14), log(0.01); length=70)),
    collect(range(0.01, ETA_MAX; length=901))
)))

function _spinodal(c, lo, hi, slo)
    for iteration in 1:70
        mid = 0.5 * (lo + hi)
        sm = _pressure_eta(c, mid).slope_reduced
        if sm == 0.0 || hi - lo < 2.0e-14
            return mid
        elseif signbit(sm) == signbit(slo)
            lo = mid
            slo = sm
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

# Partition the isotherm at its mechanically unstable intervals.
function _branches(c)
    spinodals = Float64[]
    previous_eta = SCAN_ETA[1]
    previous_slope = _pressure_eta(c, previous_eta).slope_reduced
    for j in 2:length(SCAN_ETA)
        eta = SCAN_ETA[j]
        slope = _pressure_eta(c, eta).slope_reduced
        if !(isfinite(slope) && isfinite(previous_slope))
            return NamedTuple[]
        end
        if slope == 0.0
            push!(spinodals, eta)
        elseif previous_slope != 0.0 && signbit(slope) != signbit(previous_slope)
            push!(spinodals, _spinodal(c, previous_eta, eta, previous_slope))
        end
        previous_eta = eta
        previous_slope = slope
    end
    sort!(spinodals)
    boundaries = Float64[0.0]
    for z in spinodals
        if z > boundaries[end] + 1.0e-12 && z < ETA_MAX - 1.0e-12
            push!(boundaries, z)
        end
    end
    push!(boundaries, ETA_MAX)
    branches = NamedTuple[]
    for j in 1:(length(boundaries) - 1)
        lo, hi = boundaries[j], boundaries[j + 1]
        if _pressure_eta(c, 0.5 * (lo + hi)).slope_reduced > 0.0
            pl = _pressure_eta(c, lo).P
            ph = _pressure_eta(c, hi).P
            if isfinite(pl) && isfinite(ph) && ph > pl
                push!(branches, (lo=lo, hi=hi, plo=pl, phi=ph))
            end
        end
    end
    return branches
end

function _solve_branch(c, P, branch)
    tol = branch.lo == 0.0 ? max(2.0e-11 * P, 1.0e-300) :
                            max(2.0e-11 * P, 1.0e-6)
    (P >= branch.plo - tol && P <= branch.phi + tol) || return nothing
    if branch.lo > 0.0 && abs(P - branch.plo) <= tol
        return branch.lo
    end
    abs(P - branch.phi) <= tol && return branch.hi
    lo, hi = branch.lo, branch.hi
    ideal = P * c.c / (R * c.T)
    eta = lo < ideal < hi ? ideal : 0.5 * (lo + hi)
    for iteration in 1:120
        q = _pressure_eta(c, eta)
        f = q.P - P
        isfinite(f) || return nothing
        if abs(f) <= tol && eta > 0.0
            return eta
        end
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        trial = q.slope > 0.0 ? eta - f / q.slope : NaN
        if !isfinite(trial) || !(lo < trial < hi) || trial == eta
            trial = 0.5 * (lo + hi)
        end
        trial == eta && return nothing
        eta = trial
    end
    return nothing
end

function _density_roots(c, P)
    roots = Float64[]
    for branch in _branches(c)
        eta = _solve_branch(c, P, branch)
        if eta !== nothing &&
           (isempty(roots) || abs(eta - roots[end]) > 1.0e-10)
            push!(roots, eta)
        end
    end
    return roots
end

function _thermo(c, eta)
    q = _pressure_eta(c, eta)
    (isfinite(q.Z) && q.Z > 0.0 && eta > 0.0) || return nothing
    rho = eta / c.c
    n = length(c.x)
    td = _seed(c.T, 1, n + 1)
    xd = [_seed(c.x[i], i + 1, n + 1) for i in 1:n]
    cd = _prepare(td, xd, c.m, c.sigma, c.epsilon, c.kij)
    a = _helmholtz(rho * cd.c, cd)
    ax = a.d[2:end]
    mean_ax = sum(c.x[i] * ax[i] for i in 1:n)
    common = a.v + q.Z - 1.0 - log(q.Z) - mean_ax
    lnphi = [common + ax[i] for i in 1:n]
    (isfinite(a.v) && all(isfinite, a.d) && all(isfinite, lnphi)) || return nothing
    return (
        P=q.P, rho=rho, Z=q.Z, a=a.v, aT=a.d[1], lnphi=lnphi,
        eta=eta
    )
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
        Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_TP_J_mol_K=NaN,
        Gres_J_mol=NaN, phi=fill(NaN, n), lnphi=fill(NaN, n),
        converged=false, message=message, pressure_residual=NaN
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating EOS at fixed molar density. Inputs are SI,
except segment diameters in angstrom. Zero density returns the ideal limit.
A negative calculated pressure is possible in an unstable region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    v = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _prepare(v.T, v.x, v.m, v.sigma, v.epsilon, v.kij)
    eta = rho * c.c
    eta < ETA_MAX ||
        throw(DomainError(rho, "density exceeds the hard-sphere packing limit"))
    q = _pressure_eta(c, eta)
    good = isfinite(q.P) && isfinite(q.Z) && isfinite(q.a)
    return (
        P_Pa=q.P, Z=q.Z, Ares_J_mol=R * v.T * q.a,
        converged=good, eta=eta, dP_drho=q.slope * c.c
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable density root. "vapor" selects the lowest root,
"liquid" the highest, and "stable" the least Gibbs-energy root at fixed x.

Sres_J_mol_K is the residual entropy at the same T and density, matching
the supplied public reference. Sres_TP_J_mol_K adds R*log(Z) and is the
residual entropy relative to an ideal gas at the same T and pressure.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    v = _inputs(T_K, x, m, sigma_A, epsilon_K, kij; P=P_Pa, M=molar_mass_g_mol)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    choice = String(phase)
    choice in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(v.T, v.x, v.m, v.sigma, v.epsilon, v.kij)
    roots = _density_roots(c, v.P)
    isempty(roots) && return _failed_state(length(v.x), "no stable density root found")
    eta = roots[1]
    if choice == "liquid"
        eta = roots[end]
    elseif choice == "stable"
        best_g = Inf
        for z in roots
            q = _pressure_eta(c, z)
            if q.Z > 0.0
                g = q.a + q.Z - 1.0 - log(q.Z)
                if g < best_g
                    best_g = g
                    eta = z
                end
            end
        end
    end
    q = _thermo(c, eta)
    q === nothing && return _failed_state(length(v.x), "nonfinite thermodynamic result")
    A = R * v.T * q.a
    H = R * v.T * (-v.T * q.aT + q.Z - 1.0)
    S_density = -R * (q.a + v.T * q.aT)
    S_pressure = S_density + R * log(q.Z)
    G = R * v.T * (q.a + q.Z - 1.0 - log(q.Z))
    mass_density = q.rho * sum(v.x[i] * v.M[i] for i in eachindex(v.x)) / 1000.0
    good = all(isfinite, (A, H, S_density, S_pressure, G, mass_density))
    return (
        rho_mol_m3=q.rho, rho_kg_m3=mass_density, Z=q.Z,
        Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S_density,
        Sres_TP_J_mol_K=S_pressure, Gres_J_mol=G,
        lnphi=q.lnphi, phi=exp.(q.lnphi), converged=good,
        pressure_residual=(q.P - v.P) / v.P,
        P_calculated_Pa=q.P, eta=eta, density_root_count=length(roots),
        message=good ? "converged" : "nonfinite thermodynamic result"
    )
end

function _failed_bubble(n, message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n), rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN, converged=false, message=message,
        fugacity_residual=NaN
    )
end

function _bubble_result(q, iterations)
    return (
        P_Pa=q.P, y_vapor=q.y, rho_liquid_mol_m3=q.liquid.rho,
        rho_vapor_mol_m3=q.vapor.rho, converged=true,
        fugacity_residual=maximum(abs, q.F),
        pressure_residual_liquid=(q.liquid.P - q.P) / q.P,
        pressure_residual_vapor=(q.vapor.P - q.P) / q.P,
        lnphi_liquid=q.liquid.lnphi, lnphi_vapor=q.vapor.lnphi,
        iterations=iterations, message="converged"
    )
end

function _logistic(u)
    if u >= 0.0
        return inv(1.0 + exp(-u))
    else
        z = exp(u)
        return z / (1.0 + z)
    end
end

function _bubble_eval(ctx, lp, u)
    (isfinite(lp) && isfinite(u) && -690.0 < lp < 690.0) || return nothing
    P = exp(lp)
    y1 = _logistic(u)
    (1.0e-13 < y1 < 1.0 - 1.0e-13) || return nothing
    y = [y1, 1.0 - y1]
    etaL = _solve_branch(ctx.liquid_cache, P, ctx.liquid_branch)
    etaL === nothing && return nothing
    liquid = _thermo(ctx.liquid_cache, etaL)
    liquid === nothing && return nothing
    vapor_cache = _prepare(ctx.T, y, ctx.m, ctx.sigma, ctx.epsilon, ctx.kij)
    branches = _branches(vapor_cache)
    isempty(branches) && return nothing
    # Require the actual lowest-density branch, rather than switching to
    # a liquid root when the vapor branch cannot support this pressure.
    etaV = _solve_branch(vapor_cache, P, branches[1])
    etaV === nothing && return nothing
    vapor = _thermo(vapor_cache, etaV)
    vapor === nothing && return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing
    F = [
        log(ctx.x[i]) + liquid.lnphi[i] - log(y[i]) - vapor.lnphi[i]
        for i in 1:2
    ]
    all(isfinite, F) || return nothing
    return (P=P, y=y, liquid=liquid, vapor=vapor, F=F)
end

function _newton_bubble(ctx, lp, u)
    q = _bubble_eval(ctx, lp, u)
    q === nothing && return nothing
    for iteration in 1:70
        merit = maximum(abs, q.F)
        merit < 2.0e-9 && return (q=q, iterations=iteration)
        h = 1.0e-4
        columns = Vector{Vector{Float64}}()
        for variable in 1:2
            plus = variable == 1 ? _bubble_eval(ctx, lp + h, u) :
                                   _bubble_eval(ctx, lp, u + h)
            minus = variable == 1 ? _bubble_eval(ctx, lp - h, u) :
                                    _bubble_eval(ctx, lp, u - h)
            if plus !== nothing && minus !== nothing
                push!(columns, (plus.F - minus.F) ./ (2.0 * h))
            elseif plus !== nothing
                push!(columns, (plus.F - q.F) ./ h)
            elseif minus !== nothing
                push!(columns, (q.F - minus.F) ./ h)
            else
                return nothing
            end
        end
        a, c = columns[1][1], columns[1][2]
        b, d = columns[2][1], columns[2][2]
        determinant = a * d - b * c
        (isfinite(determinant) && abs(determinant) > 1.0e-13) || return nothing
        dl = (-d * q.F[1] + b * q.F[2]) / determinant
        du = (c * q.F[1] - a * q.F[2]) / determinant
        all(isfinite, (dl, du)) || return nothing
        scale = max(1.0, abs(dl) / 1.5, abs(du) / 3.0)
        dl /= scale
        du /= scale
        accepted = false
        alpha = 1.0
        for backtrack in 1:20
            trial = _bubble_eval(ctx, lp + alpha * dl, u + alpha * du)
            if trial !== nothing
                trial_merit = maximum(abs, trial.F)
                if trial_merit < merit * (1.0 - 1.0e-4 * alpha) ||
                   trial_merit < 2.0e-9
                    lp += alpha * dl
                    u += alpha * du
                    q = trial
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _pure_saturation(v, active)
    c = _prepare(
        v.T, [1.0], [v.m[active]], [v.sigma[active]],
        [v.epsilon[active]], zeros(1, 1)
    )
    branches = _branches(c)
    length(branches) >= 2 || return nothing
    vapor_branch = branches[1]
    liquid_branch = branches[end]
    low = max(liquid_branch.plo, 0.0)
    high = min(vapor_branch.phi, liquid_branch.phi)
    high > low && high > 0.0 || return nothing
    plo = low > 0.0 ? low + max(1.0e-6, 1.0e-8 * low) :
                        max(1.0e-9, high * 1.0e-12)
    phi = high - max(1.0e-6, high * 1.0e-8)
    phi > plo || return nothing
    function at_pressure(P)
        el = _solve_branch(c, P, liquid_branch)
        ev = _solve_branch(c, P, vapor_branch)
        (el === nothing || ev === nothing) && return nothing
        l = _thermo(c, el)
        g = _thermo(c, ev)
        (l === nothing || g === nothing) && return nothing
        l.rho > g.rho * (1.0 + 1.0e-6) || return nothing
        return (P=P, liquid=l, vapor=g, f=l.lnphi[1] - g.lnphi[1])
    end
    qlo, qhi = at_pressure(plo), at_pressure(phi)
    (qlo === nothing || qhi === nothing) && return nothing
    qlo.f * qhi.f <= 0.0 || return nothing
    ll, lh = log(plo), log(phi)
    for iteration in 1:100
        lm = 0.5 * (ll + lh)
        q = at_pressure(exp(lm))
        q === nothing && return nothing
        if abs(q.f) < 2.0e-9
            return (q=q, iterations=iteration)
        elseif signbit(q.f) == signbit(qlo.f)
            ll = lm
            qlo = q
        else
            lh = lm
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary vapor-liquid equilibrium for prescribed liquid
composition. Returns a failure flag if no distinct converged phases are
found. Pure systems and binary pure-component endpoints are also supported.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    v = _inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij; M=molar_mass_g_mol
    )
    n = length(v.x)
    if n == 1 || any(z -> z == 0.0, v.x)
        active = argmax(v.x)
        sat = _pure_saturation(v, active)
        sat === nothing && return _failed_bubble(n, "no pure-fluid saturation found")
        q = sat.q
        return (
            P_Pa=q.P, y_vapor=copy(v.x),
            rho_liquid_mol_m3=q.liquid.rho, rho_vapor_mol_m3=q.vapor.rho,
            converged=true, fugacity_residual=abs(q.f),
            pressure_residual_liquid=(q.liquid.P - q.P) / q.P,
            pressure_residual_vapor=(q.vapor.P - q.P) / q.P,
            iterations=sat.iterations, message="converged"
        )
    end
    cL = _prepare(v.T, v.x, v.m, v.sigma, v.epsilon, v.kij)
    branches = _branches(cL)
    isempty(branches) && return _failed_bubble(n, "no liquid density branch")
    branch = branches[end]
    lower = max(0.0, branch.plo)
    upper = branch.phi
    upper > lower && upper > 0.0 ||
        return _failed_bubble(n, "no positive pressure on liquid branch")
    ctx = (
        T=v.T, x=v.x, m=v.m, sigma=v.sigma, epsilon=v.epsilon, kij=v.kij,
        liquid_cache=cL, liquid_branch=branch
    )
    # Infer a starting pressure and composition from liquid fugacities.
    # This works for either component order and for supercritical solutes.
    probe = max(1000.0, 1.03 * lower, 0.001 * R * v.T / cL.c)
    probe = min(probe, lower + 0.8 * (upper - lower))
    eta = _solve_branch(cL, probe, branch)
    eta === nothing && return _failed_bubble(n, "initial liquid root failed")
    qL = _thermo(cL, eta)
    qL === nothing && return _failed_bubble(n, "initial liquid properties failed")
    lf = [log(v.x[i]) + qL.lnphi[i] + log(probe) for i in 1:2]
    lfmax = max(lf[1], lf[2])
    lpbase = lfmax + log(exp(lf[1] - lfmax) + exp(lf[2] - lfmax))
    ubase = clamp(lf[1] - lf[2], -25.0, 25.0)
    min_pressure = lower > 0.0 ? lower * (1.0 + 1.0e-7) + 1.0e-5 : 1.0e-8
    max_pressure = upper * (1.0 - 1.0e-7)
    max_pressure > min_pressure ||
        return _failed_bubble(n, "empty admissible pressure interval")
    factors = (1.0, 0.5, 1.5, 0.25, 2.0, 0.1, 4.0)
    for factor in factors
        lp = clamp(lpbase + log(factor), log(min_pressure), log(max_pressure))
        answer = _newton_bubble(ctx, lp, ubase)
        answer !== nothing && return _bubble_result(answer.q, answer.iterations)
    end
    # Additional composition starts handle strongly nonideal mixtures.
    for y1 in (0.05, 0.2, 0.5, 0.8, 0.95)
        u = log(y1 / (1.0 - y1))
        for factor in (0.5, 1.0, 2.0)
            lp = clamp(lpbase + log(factor), log(min_pressure), log(max_pressure))
            answer = _newton_bubble(ctx, lp, u)
            answer !== nothing && return _bubble_result(answer.q, answer.iterations)
        end
    end
    return _failed_bubble(n, "bubble iteration did not find distinct equilibrium phases")
end

end