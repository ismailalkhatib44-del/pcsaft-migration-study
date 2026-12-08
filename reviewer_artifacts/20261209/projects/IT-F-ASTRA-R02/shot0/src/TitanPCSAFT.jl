module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH_MAX = ETA_MAX * (1.0 - 1.0e-10)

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

# Univariate forward differentiation. d2 stores the actual second derivative,
# not its Taylor coefficient. This small internal type avoids external packages
# and numerical differentiation of the thermodynamic potential.
struct _D <: Number
    v::Float64
    d1::Float64
    d2::Float64
end

_D(v::Real) = _D(Float64(v), 0.0, 0.0)
Base.zero(::Type{_D}) = _D(0.0)
Base.zero(::_D) = _D(0.0)
Base.one(::Type{_D}) = _D(1.0)
Base.one(::_D) = _D(1.0)

Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d1 + b.d1, a.d2 + b.d2)
Base.:+(a::_D, b::Real) = _D(a.v + b, a.d1, a.d2)
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, -a.d1, -a.d2)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d1 - b.d1, a.d2 - b.d2)
Base.:-(a::_D, b::Real) = _D(a.v - b, a.d1, a.d2)
Base.:-(a::Real, b::_D) = _D(a) - b
Base.:*(a::_D, b::_D) = _D(
    a.v * b.v,
    a.d1 * b.v + a.v * b.d1,
    a.d2 * b.v + 2.0 * a.d1 * b.d1 + a.v * b.d2
)
Base.:*(a::_D, b::Real) = _D(a.v * b, a.d1 * b, a.d2 * b)
Base.:*(a::Real, b::_D) = b * a

function Base.inv(a::_D)
    v = inv(a.v)
    return _D(v, -a.d1 * v^2, 2.0 * a.d1^2 * v^3 - a.d2 * v^2)
end

Base.:/(a::_D, b::_D) = a * inv(b)
Base.:/(a::_D, b::Real) = a * inv(b)
Base.:/(a::Real, b::_D) = a * inv(b)

function Base.:^(a::_D, n::Integer)
    n == 0 && return _D(1.0)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    return _D(
        a.v^n,
        n * a.v^(n - 1) * a.d1,
        n * a.v^(n - 1) * a.d2 +
        n * (n - 1) * a.v^(n - 2) * a.d1^2
    )
end

Base.literal_pow(::typeof(^), a::_D, ::Val{p}) where {p} = a^p

function Base.exp(a::_D)
    v = exp(a.v)
    return _D(v, v * a.d1, v * (a.d2 + a.d1^2))
end

function Base.log(a::_D)
    return _D(log(a.v), a.d1 / a.v, a.d2 / a.v - (a.d1 / a.v)^2)
end

function Base.log1p(a::_D)
    u = 1.0 + a.v
    return _D(log1p(a.v), a.d1 / u, a.d2 / u - (a.d1 / u)^2)
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    w = Float64.(v)
    all(isfinite, w) || throw(ArgumentError("$label must contain finite numbers"))
    return w
end

function _positive_scalar(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    w = Float64(v)
    isfinite(w) && w > 0.0 ||
        throw(ArgumentError("$label must be finite and strictly positive"))
    return w
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "temperature")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter vectors must match composition"))
    all(z -> z > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))
    all(z -> z isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * (1.0 + max(abs(kk[i, j]), abs(kk[j, i]))) ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return T, xx, _Model(mm, ss, ee, kk)
end

function _masses(mass, n)
    w = _vector(mass, "molar_mass_g_mol")
    length(w) == n || throw(ArgumentError("molar masses must match composition"))
    all(z -> z > 0.0, w) || throw(ArgumentError("molar masses must be positive"))
    return w
end

# Temperature/composition-dependent quantities, independent of molar density.
# Composition is deliberately NOT normalized here: unconstrained derivatives
# with respect to x are needed in Appendix A.33.
function _prepare(T, x, model::_Model)
    n = length(x)
    d = [model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in 1:n]
    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        xm = x[i] * model.m[i]
        q0 += xm
        q1 += xm * d[i]
        q2 += xm * d[i]^2
        q3 += xm * d[i]^3
    end
    f1 = (q0 - 1.0) / q0
    f2 = f1 * (q0 - 2.0) / q0
    aa = ntuple(i -> A_COEFF[i][1] + f1 * A_COEFF[i][2] +
                     f2 * A_COEFF[i][3], 7)
    bb = ntuple(i -> B_COEFF[i][1] + f1 * B_COEFF[i][2] +
                     f2 * B_COEFF[i][3], 7)
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sig = (model.sigma[i] + model.sigma[j]) / 2.0
        e = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
            (1.0 - model.kij[i, j]) / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sig^3
        s1 += w * e
        s2 += w * e^2
    end
    c = pi / 6.0 * NUMBER_DENSITY_FACTOR
    return (
        d = d,
        chain = [x[i] * (model.m[i] - 1.0) for i in 1:n],
        mbar = q0,
        pack = c * q3,
        z2 = c * q2,
        hs1 = 3.0 * q1 * q2 / (q0 * q3),
        hs2 = q2^3 / (q0 * q3^2),
        aa = aa,
        bb = bb,
        s1 = s1,
        s2 = s2
    )
end

function _check_context(c)
    isfinite(c.pack) && c.pack > 0.0 ||
        throw(DomainError(c.pack, "parameters exceed the supported floating-point scale"))
    return c
end

function _poly(eta, coeff)
    p = coeff[7]
    for i in 6:-1:1
        p = p * eta + coeff[i]
    end
    return p
end

# alpha = Ares/(nRT), Gross and Sadowski A.3--A.19.
# The moment-ratio form of A.6 removes density divisions and is regular at zero
# density. log1p also preserves the dilute-gas limit.
function _alpha(rho, c)
    eta = rho * c.pack
    z2 = rho * c.z2
    u = 1.0 - eta
    ahs = c.hs1 * eta / u + c.hs2 * eta / u^2 +
          (c.hs2 - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs
    for i in eachindex(c.d)
        di = c.d[i]
        gm1 = eta / u + 1.5 * di * z2 / u^2 +
              0.5 * di^2 * z2^2 / u^3
        ahc -= c.chain[i] * log1p(gm1)
    end
    C1 = inv(1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - c.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u^2 * (2.0 - eta)^2))
    I1 = _poly(eta, c.aa)
    I2 = _poly(eta, c.bb)
    adisp = -pi * NUMBER_DENSITY_FACTOR * rho *
            (2.0 * I1 * c.s1 + c.mbar * C1 * I2 * c.s2)
    return ahc + adisp
end

function _eta_properties(T, eta::Float64, c)
    a = _alpha(_D(eta, 1.0, 0.0) / c.pack, c)
    Z = 1.0 + eta * a.d1
    scale = R * T / c.pack
    P = scale * eta * Z
    dp = scale * (1.0 + 2.0 * eta * a.d1 + eta^2 * a.d2)
    return (P = P, Z = Z, alpha = a.v, dp = dp)
end

struct _Branch
    lo::Float64
    hi::Float64
    plo::Float64
    phi::Float64
end

# Refine a local extremum of dP/deta. This detects narrow spinodal pairs
# near criticality even when both lie between initial grid points.
function _slope_extremum(T, c, lo, hi, signfactor)
    g = (sqrt(5.0) - 1.0) / 2.0
    a = lo
    b = hi
    u = b - g * (b - a)
    v = a + g * (b - a)
    fu = signfactor * _eta_properties(T, u, c).dp
    fv = signfactor * _eta_properties(T, v, c).dp
    for _ in 1:48
        if fu <= fv
            b = v
            v = u
            fv = fu
            u = b - g * (b - a)
            fu = signfactor * _eta_properties(T, u, c).dp
        else
            a = u
            u = v
            fu = fv
            v = a + g * (b - a)
            fv = signfactor * _eta_properties(T, v, c).dp
        end
    end
    return (a + b) / 2.0
end

function _stationary(T, c, lo, hi, dlo)
    for _ in 1:80
        mid = (lo + hi) / 2.0
        dm = _eta_properties(T, mid, c).dp
        isfinite(dm) || return nothing
        if dm == 0.0 || mid == lo || mid == hi
            return mid
        end
        if signbit(dm) == signbit(dlo)
            lo = mid
            dlo = dm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

# Split the isotherm into monotone, mechanically stable branches.
function _topology(T, c)
    grid = sort!(unique!(vcat(
        collect(range(0.0, ETA_SEARCH_MAX; length = 401)),
        exp.(collect(range(log(1.0e-14), log(0.10); length = 81)))
    )))
    slopes = [_eta_properties(T, e, c).dp for e in grid]
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        l, v, r = slopes[i - 1], slopes[i], slopes[i + 1]
        if all(isfinite, (l, v, r))
            if l > 0.0 && v > 0.0 && r > 0.0 && v <= l && v <= r
                e = _slope_extremum(T, c, grid[i - 1], grid[i + 1], 1.0)
                _eta_properties(T, e, c).dp < 0.0 && push!(extra, e)
            elseif l < 0.0 && v < 0.0 && r < 0.0 && v >= l && v >= r
                e = _slope_extremum(T, c, grid[i - 1], grid[i + 1], -1.0)
                _eta_properties(T, e, c).dp > 0.0 && push!(extra, e)
            end
        end
    end
    if !isempty(extra)
        append!(grid, extra)
        sort!(grid)
        unique!(grid)
        slopes = [_eta_properties(T, e, c).dp for e in grid]
    end

    cuts = Float64[0.0, ETA_SEARCH_MAX]
    for i in 1:(length(grid) - 1)
        dl = slopes[i]
        dr = slopes[i + 1]
        if isfinite(dl) && isfinite(dr)
            dl == 0.0 && push!(cuts, grid[i])
            if signbit(dl) != signbit(dr)
                e = _stationary(T, c, grid[i], grid[i + 1], dl)
                e === nothing || push!(cuts, e)
            end
        end
    end
    sort!(cuts)
    unique!(cuts)
    branches = _Branch[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        hi > lo || continue
        pm = _eta_properties(T, (lo + hi) / 2.0, c)
        pl = _eta_properties(T, lo, c).P
        ph = _eta_properties(T, hi, c).P
        if isfinite(pm.dp) && pm.dp > 0.0 &&
           isfinite(pl) && isfinite(ph) && ph > pl
            push!(branches, _Branch(lo, hi, pl, ph))
        end
    end
    return branches
end

function _pressure_tolerance(P, T, eta, c)
    return 8.0e-12 * P +
           64.0 * eps(Float64) * (R * T / c.pack) * max(eta, 1.0e-12)
end

# Safeguarded Newton on a monotone pressure interval.
function _branch_root(T, P, c, branch::_Branch)
    lo, hi = branch.lo, branch.hi
    tlo = _pressure_tolerance(P, T, lo, c)
    thi = _pressure_tolerance(P, T, hi, c)
    P >= branch.plo - tlo && P <= branch.phi + thi || return nothing
    if lo > 0.0 && abs(branch.plo - P) <= tlo
        return lo
    end
    abs(branch.phi - P) <= thi && return hi
    eta = clamp(P * c.pack / (R * T),
                lo + 0.1 * (hi - lo), hi - 0.1 * (hi - lo))
    best = eta
    besterr = Inf
    for _ in 1:120
        pr = _eta_properties(T, eta, c)
        isfinite(pr.P) && isfinite(pr.dp) || return nothing
        f = pr.P - P
        err = abs(f)
        if err < besterr
            best, besterr = eta, err
        end
        err <= _pressure_tolerance(P, T, eta, c) && return eta
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        next = pr.dp > 0.0 ? eta - f / pr.dp : (lo + hi) / 2.0
        if !isfinite(next) || !(lo < next < hi)
            next = (lo + hi) / 2.0
        end
        if next == eta || next == lo || next == hi
            break
        end
        eta = next
    end
    besterr <= 8.0 * _pressure_tolerance(P, T, best, c) && return best
    return nothing
end

function _density_roots(T, P, c, branches)
    roots = Float64[]
    for b in branches
        e = _branch_root(T, P, c, b)
        if e !== nothing && e > 0.0
            pr = _eta_properties(T, e, c)
            if isfinite(pr.Z) && pr.Z > 0.0
                if isempty(roots) || abs(e - roots[end]) > 2.0e-12
                    push!(roots, e)
                end
            end
        end
    end
    return roots
end

function _fugacity(T, eta, x, model, c)
    pr = _eta_properties(T, eta, c)
    rho = eta / c.pack
    pr.Z > 0.0 || return nothing
    n = length(x)
    grad = zeros(n)
    if n > 1
        for k in 1:n
            xd = [_D(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
            grad[k] = _alpha(rho, _prepare(T, xd, model)).d1
        end
    end
    weighted = sum(x[i] * grad[i] for i in 1:n)
    mu = [pr.alpha + pr.Z - 1.0 + grad[i] - weighted for i in 1:n]
    lnphi = [v - log(pr.Z) for v in mu]
    all(isfinite, lnphi) || return nothing
    return (rho = rho, Z = pr.Z, alpha = pr.alpha, lnphi = lnphi, mu = mu)
end

function _state_failure(n, reason)
    return (
        rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, Z = NaN,
        Ares_J_mol = NaN, Hres_J_mol = NaN, Sres_J_mol_K = NaN,
        Sres_TP_J_mol_K = NaN, Gres_J_mol = NaN,
        lnphi = fill(NaN, n), mu_res_over_RT = fill(NaN, n),
        converged = false, reason = reason
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT isotherm at molar density.
Return P_Pa, Z, Ares_J_mol, converged, and derivative/stability diagnostics.
Zero density is accepted and gives the exact ideal-gas limiting values.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _check_context(_prepare(T, xx, model))
    eta = rho * c.pack
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below pi/(3*sqrt(2))"))
    pr = _eta_properties(T, eta, c)
    ok = all(isfinite, (pr.P, pr.Z, pr.alpha, pr.dp))
    return (
        P_Pa = pr.P, Z = pr.Z, Ares_J_mol = R * T * pr.alpha,
        rho_mol_m3 = rho, eta = eta, dP_drho = pr.dp * c.pack,
        mechanically_stable = pr.dp > 0.0,
        converged = ok, reason = ok ? "" : "nonfinite EOS evaluation"
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density ("vapor"), highest-density ("liquid"), or
minimum-Gibbs-energy ("stable") mechanically stable homogeneous density root.
Sres_J_mol_K is the residual entropy at the same T and density, matching the
supplied public table. Sres_TP_J_mol_K uses the ideal gas at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_scalar(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _check_context(_prepare(T, xx, model))
    branches = _topology(T, c)
    roots = _density_roots(T, P, c, branches)
    isempty(roots) &&
        return _state_failure(length(xx), "no admissible stable density root")

    eta = roots[1]
    if ph == "liquid"
        eta = roots[end]
    elseif ph == "stable"
        gbest = Inf
        for e in roots
            pr = _eta_properties(T, e, c)
            g = pr.alpha + pr.Z - 1.0 - log(pr.Z)
            if g < gbest
                eta, gbest = e, g
            end
        end
    end
    f = _fugacity(T, eta, xx, model, c)
    f === nothing && return _state_failure(length(xx), "nonfinite fugacity")

    at = _alpha(f.rho, _prepare(_D(T, 1.0, 0.0), xx, model))
    A = R * T * f.alpha
    H = R * T * (-T * at.d1 + f.Z - 1.0)
    S = -R * (f.alpha + T * at.d1)
    STP = S + R * log(f.Z)
    G = R * T * (f.alpha + f.Z - 1.0 - log(f.Z))
    mean_mass = sum(xx[i] * masses[i] for i in eachindex(xx)) / 1000.0
    ok = all(isfinite, (f.rho, A, H, S, STP, G))
    return (
        T_K = T, P_Pa = P, rho_mol_m3 = f.rho,
        rho_mass_kg_m3 = f.rho * mean_mass, eta = eta, Z = f.Z,
        Ares_J_mol = A, Hres_J_mol = H, Sres_J_mol_K = S,
        Sres_TP_J_mol_K = STP, Gres_J_mol = G,
        lnphi = f.lnphi, mu_res_over_RT = f.mu,
        density_root_count = length(roots),
        converged = ok, reason = ok ? "" : "nonfinite caloric evaluation"
    )
end

function _pure_model(model, i)
    return _Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1))
end

# Pure-fluid saturation is also used to initialize binary bubble calculations.
function _saturation_residual(T, P, c, vapor::_Branch, liquid::_Branch)
    ev = _branch_root(T, P, c, vapor)
    el = _branch_root(T, P, c, liquid)
    (ev === nothing || el === nothing) && return nothing
    el > ev * (1.0 + 1.0e-7) || return nothing
    pv = _eta_properties(T, ev, c)
    pl = _eta_properties(T, el, c)
    pv.Z > 0.0 && pl.Z > 0.0 || return nothing
    f = pl.alpha + pl.Z - 1.0 - log(pl.Z) -
        (pv.alpha + pv.Z - 1.0 - log(pv.Z))
    isfinite(f) || return nothing
    return (f = f, rhoL = el / c.pack, rhoV = ev / c.pack)
end

function _pure_saturation(T, model)
    c = _check_context(_prepare(T, [1.0], model))
    branches = _topology(T, c)
    length(branches) >= 2 || return nothing
    vapor, liquid = first(branches), last(branches)
    plo = max(0.0, vapor.plo, liquid.plo)
    phi = min(vapor.phi, liquid.phi)
    phi > plo && phi > 0.0 || return nothing
    pmin = max(phi * 1.0e-14, plo + (phi - plo) * 1.0e-12, 1.0e-12)
    pmax = phi - (phi - plo) * 1.0e-10
    pmax > pmin || return nothing
    logs = collect(range(log(pmin), log(pmax); length = 65))
    prev = nothing
    prevlog = logs[1]
    left = NaN
    right = NaN
    fl = NaN
    for lp in logs
        val = _saturation_residual(T, exp(lp), c, vapor, liquid)
        if val !== nothing
            if abs(val.f) < 1.0e-9
                return (P = exp(lp), rhoL = val.rhoL, rhoV = val.rhoV)
            end
            if prev !== nothing && signbit(prev.f) != signbit(val.f)
                left, right, fl = prevlog, lp, prev.f
                break
            end
            prev, prevlog = val, lp
        else
            prev = nothing
        end
    end
    isfinite(left) || return nothing
    best = nothing
    bestlp = NaN
    besterr = Inf
    for _ in 1:90
        lp = (left + right) / 2.0
        val = _saturation_residual(T, exp(lp), c, vapor, liquid)
        val === nothing && return nothing
        if abs(val.f) < besterr
            best, bestlp, besterr = val, lp, abs(val.f)
        end
        abs(val.f) < 1.0e-9 && break
        if signbit(val.f) == signbit(fl)
            left, fl = lp, val.f
        else
            right = lp
        end
        right - left < 2.0e-12 && break
    end
    best !== nothing && besterr < 2.0e-7 || return nothing
    return (P = exp(bestlp), rhoL = best.rhoL, rhoV = best.rhoV)
end

function _vapor_composition(q)
    if q >= 0.0
        t = exp(-q)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(q)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _bubble_failure(x, reason)
    return (
        P_Pa = NaN, y_vapor = copy(x),
        rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
        converged = false, reason = reason,
        fugacity_log_residual = [NaN, NaN], iterations = 0
    )
end

# Use outer branches strictly here. Falling through a spinodal to the other
# phase would create a spurious, homogeneous "bubble point".
function _bubble_trial(lp, q, data)
    isfinite(lp) && isfinite(q) && abs(lp) < 600.0 && abs(q) < 600.0 ||
        return nothing
    P = exp(lp)
    T = data.T

    if !haskey(data.lcache, lp)
        length(data.lcache) > 512 && empty!(data.lcache)
        el = _branch_root(T, P, data.cl, last(data.bl))
        data.lcache[lp] = el === nothing ? nothing :
            _fugacity(T, el, data.x, data.model, data.cl)
    end
    l = data.lcache[lp]
    l === nothing && return nothing

    if !haskey(data.vcache, q)
        length(data.vcache) > 512 && empty!(data.vcache)
        y = _vapor_composition(q)
        cv = _prepare(T, y, data.model)
        bv = _topology(T, cv)
        data.vcache[q] = (y = y, c = cv, branches = bv)
    end
    vc = data.vcache[q]
    isempty(vc.branches) && return nothing
    ev = _branch_root(T, P, vc.c, first(vc.branches))
    ev === nothing && return nothing
    v = _fugacity(T, ev, vc.y, data.model, vc.c)
    v === nothing && return nothing
    l.rho > v.rho * (1.0 + 1.0e-6) || return nothing

    F = (
        log(data.x[1]) + l.lnphi[1] - log(vc.y[1]) - v.lnphi[1],
        log(data.x[2]) + l.lnphi[2] - log(vc.y[2]) - v.lnphi[2]
    )
    all(isfinite, F) || return nothing
    return (F = F, P = P, y = vc.y, liquid = l, vapor = v)
end

_resnorm(t) = max(abs(t.F[1]), abs(t.F[2]))

function _column(minus, plus, base, h)
    if minus !== nothing && plus !== nothing
        return ((plus.F[1] - minus.F[1]) / (2.0 * h),
                (plus.F[2] - minus.F[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.F[1] - base.F[1]) / h,
                (plus.F[2] - base.F[2]) / h)
    elseif minus !== nothing
        return ((base.F[1] - minus.F[1]) / h,
                (base.F[2] - minus.F[2]) / h)
    end
    return nothing
end

function _bubble_newton(lp, q, data)
    base = _bubble_trial(lp, q, data)
    base === nothing && return nothing
    for iter in 1:55
        norm0 = _resnorm(base)
        if norm0 < 5.0e-9
            return (trial = base, iterations = iter)
        end
        h = 2.0e-4
        cp = _column(_bubble_trial(lp - h, q, data),
                     _bubble_trial(lp + h, q, data), base, h)
        cq = _column(_bubble_trial(lp, q - h, data),
                     _bubble_trial(lp, q + h, data), base, h)
        (cp === nothing || cq === nothing) && return nothing
        a, c = cp
        b, d = cq
        det = a * d - b * c
        scalej = max(abs(a), abs(b), abs(c), abs(d))
        isfinite(det) && abs(det) > 1.0e-13 * max(1.0, scalej^2) ||
            return nothing
        f1, f2 = base.F
        dp = (-d * f1 + b * f2) / det
        dq = (c * f1 - a * f2) / det
        all(isfinite, (dp, dq)) || return nothing
        damp = max(1.0, abs(dp) / 2.0, abs(dq) / 4.0)
        dp /= damp
        dq /= damp
        accepted = false
        step = 1.0
        for _ in 1:16
            lpn = lp + step * dp
            qn = q + step * dq
            trial = _bubble_trial(lpn, qn, data)
            if trial !== nothing &&
               (_resnorm(trial) < norm0 * (1.0 - 1.0e-4 * step) ||
                _resnorm(trial) < 5.0e-9)
                lp, q, base = lpn, qn, trial
                accepted = true
                break
            end
            step /= 2.0
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point from equality of both component
fugacities. Pure-composition endpoints use a pure-fluid saturation solve.
A failed search or absence of separated liquid/vapor roots gives
converged=false. Association, polar terms, and global multiphase stability
analysis are outside this model.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(T, _pure_model(model, i))
        sat === nothing &&
            return _bubble_failure(x, "no separated pure-fluid saturation solution")
        return (
            P_Pa = sat.P, y_vapor = copy(x),
            rho_liquid_mol_m3 = sat.rhoL, rho_vapor_mol_m3 = sat.rhoV,
            converged = true, reason = "",
            fugacity_log_residual = [0.0, 0.0], iterations = 0
        )
    end

    cl = _check_context(_prepare(T, x, model))
    bl = _topology(T, cl)
    isempty(bl) && return _bubble_failure(x, "no stable liquid density branch")
    estimates = zeros(2)
    for i in 1:2
        pure = _pure_model(model, i)
        sat = _pure_saturation(T, pure)
        ci = _check_context(_prepare(T, [1.0], pure))
        # This scale only initializes the solver when pure saturation does not
        # exist at T; it never replaces the EOS or a fugacity equation.
        estimates[i] = sat === nothing ? 0.06 * R * T / ci.pack : sat.P
    end
    pseed = sum(x .* estimates)
    qseed = log(x[1]) + log(estimates[1]) -
            log(x[2]) - log(estimates[2])
    qx = log(x[1]) - log(x[2])
    qstarts = unique([qseed, qx, qseed + 2.0, qseed - 2.0, -qseed])
    data = (
        T = T, x = x, model = model, cl = cl, bl = bl,
        lcache = Dict{Float64, Any}(), vcache = Dict{Float64, Any}()
    )
    for factor in (1.0, 0.25, 4.0, 0.0625, 16.0)
        P = pseed * factor
        minp = max(0.0, last(bl).plo)
        maxp = last(bl).phi
        if P <= minp
            P = minp + max(1.0e-8, abs(minp) * 1.0e-5)
        end
        if P >= maxp
            P = minp + 0.9 * (maxp - minp)
        end
        isfinite(P) && P > 0.0 || continue
        for q in qstarts
            result = _bubble_newton(log(P), q, data)
            if result !== nothing
                t = result.trial
                return (
                    P_Pa = t.P, y_vapor = copy(t.y),
                    rho_liquid_mol_m3 = t.liquid.rho,
                    rho_vapor_mol_m3 = t.vapor.rho,
                    converged = true, reason = "",
                    fugacity_log_residual = [t.F[1], t.F[2]],
                    iterations = result.iterations
                )
            end
        end
    end
    return _bubble_failure(x,
        "bubble search did not converge to separated phases; coexistence may be absent")
end

end # module