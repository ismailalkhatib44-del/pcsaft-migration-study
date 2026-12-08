module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const MOLECULES_PER_A3_PER_MOLAR_DENSITY = N_A * 1.0e-30

# Gross and Sadowski (2001), Table 1. Each tuple is (c0, c1, c2).
const A_COEFFICIENTS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)

const B_COEFFICIENTS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    values = Float64.(collect(v))
    all(isfinite, values) || throw(ArgumentError("$label must contain finite values"))
    return values
end

function _parameters(m, sigma, epsilon, kij)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(sv) == n && length(ev) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(t -> t > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t >= 0.0, ev) || throw(ArgumentError("epsilon_K must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kv[i, j] + kv[j, i]) / 2.0
            kv[i, j] = value
            kv[j, i] = value
        end
    end
    return Parameters(mv, sv, ev, kv)
end

function _composition(x, n)
    xv = _vector(x, "composition")
    length(xv) == n || throw(ArgumentError("composition has the wrong length"))
    all(t -> t >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xv)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xv ./ total
end

function _positive(value, label)
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _masses(mass, n)
    values = _vector(mass, "molar_mass_g_mol")
    length(values) == n ||
        throw(ArgumentError("molar masses have the wrong length"))
    all(t -> t > 0.0, values) ||
        throw(ArgumentError("molar masses must be positive"))
    return values
end

# This function intentionally permits complex temperature or unnormalized
# complex composition. Derivatives use that analytic extension at fixed
# molecular (equivalently molar) density.
function _prepare(T, x, p::Parameters)
    n = length(p.m)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    q = [sum(x[i] * p.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mbar = q[1]
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ac = [c[1] + f1 * c[2] + f2 * c[3] for c in A_COEFFICIENTS]
    bc = [c[1] + f1 * c[2] + f2 * c[3] for c in B_COEFFICIENTS]
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        s1 += weight * eij
        s2 += weight * eij^2
    end
    alpha = (pi / 6.0) * MOLECULES_PER_A3_PER_MOLAR_DENSITY * q[4]
    return (T=T, x=x, p=p, d=d, q=q, mbar=mbar,
            ac=ac, bc=bc, s1=s1, s2=s2, alpha=alpha)
end

function _check_prepared(pr)
    isfinite(pr.alpha) && pr.alpha > 0.0 &&
        all(isfinite, pr.q) && isfinite(pr.s1) && isfinite(pr.s2) ||
        throw(DomainError(pr.alpha, "parameters exceed the numerical range"))
    return pr
end

function _polynomial(c, eta)
    value = c[7]
    derivative = zero(eta)
    for j in 6:-1:1
        derivative = derivative * eta + value
        value = value * eta + c[j]
    end
    return value, value + eta * derivative
end

# Dimensionless residual Helmholtz energy and analytic compressibility factor.
# Moment ratios avoid division by density and give an exact vacuum limit.
function _eta_terms(pr, eta)
    q0, q1, q2, q3 = pr.q
    u = 1.0 - eta
    ratio1 = q1 * q2 / (q0 * q3)
    ratio2 = q2^3 / (q0 * q3^2)
    zeta2 = eta * q2 / q3
    number_density = eta / ((pi / 6.0) * q3)

    ahs = 3.0 * eta * ratio1 / u +
          eta * ratio2 / u^2 +
          (ratio2 - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * eta * ratio1 / u^2 +
          eta^2 * ratio2 * (3.0 - eta) / u^3

    ahc = pr.mbar * ahs
    zhc = pr.mbar * zhs
    for i in eachindex(pr.d)
        di = pr.d[i]
        gm1 = eta / u + 1.5 * di * zeta2 / u^2 +
              0.5 * di^2 * zeta2^2 / u^3
        rhodg = eta / u^2 +
                (di / 2.0) * (3.0 * zeta2 / u^2 +
                              6.0 * zeta2 * eta / u^3) +
                (di / 2.0)^2 * (4.0 * zeta2^2 / u^3 +
                                6.0 * zeta2^2 * eta / u^4)
        weight = pr.x[i] * (pr.p.m[i] - 1.0)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rhodg / (1.0 + gm1)
    end

    I1, d_eta_I1 = _polynomial(pr.ac, eta)
    I2, d_eta_I2 = _polynomial(pr.bc, eta)

    C1 = inv(1.0 +
             pr.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - pr.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u^2 * (2.0 - eta)^2))
    C2 = -C1^2 *
         (pr.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
          (1.0 - pr.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u^3 * (2.0 - eta)^3))

    adisp = -2.0 * pi * number_density * I1 * pr.s1 -
            pi * number_density * pr.mbar * C1 * I2 * pr.s2
    zdisp = -2.0 * pi * number_density * d_eta_I1 * pr.s1 -
            pi * number_density * pr.mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * pr.s2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp)
end

_eta_pressure(pr, eta) = R * pr.T * eta * _eta_terms(pr, eta).Z / pr.alpha

function _dpdeta(pr, eta)
    h = 1.0e-20
    return imag(_eta_pressure(pr, complex(eta, h))) / h
end

# Returns nothing for a numerical failure, rather than an unverified iterate.
function _bracket_root(f, a, b; rtol=8.0 * eps(Float64), atol=0.0, maxiter=220)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) || return nothing
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) == signbit(fb) && return nothing
    best, bestf = abs(fa) < abs(fb) ? (a, fa) : (b, fb)
    for iteration in 1:maxiter
        mid = a + (b - a) / 2.0
        if mid == a || mid == b
            return best
        end
        fm = f(mid)
        isfinite(fm) || return nothing
        if abs(fm) < abs(bestf)
            best, bestf = mid, fm
        end
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
        if b - a <= atol + rtol * max(abs(a), abs(b), floatmin(Float64))
            return best
        end
    end
    return nothing
end

function _minimum(f, a, b)
    golden = (sqrt(5.0) - 1.0) / 2.0
    c = b - golden * (b - a)
    d = a + golden * (b - a)
    fc, fd = f(c), f(d)
    for iteration in 1:55
        if fc < fd
            b, d, fd = d, c, fc
            c = b - golden * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + golden * (b - a)
            fd = f(d)
        end
    end
    return fc < fd ? (c, fc) : (d, fd)
end

const ETA_MAX = 1.0 - 1.0e-7
const ETA_GRID = vcat(
    [0.0],
    exp.(range(log(1.0e-12), log(0.01), length=80)),
    collect(range(0.01, 0.9, length=480))[2:end],
    collect(range(0.9, ETA_MAX, length=80))[2:end],
)

# Split the isotherm at spinodals, then retain mechanically stable intervals.
# Refining sampled derivative minima also detects narrow near-critical loops.
function _mechanical_branches(pr)
    grid = ETA_GRID
    derivative = [_dpdeta(pr, eta) for eta in grid]
    stationary = Float64[]
    for j in 1:(length(grid) - 1)
        da, db = derivative[j], derivative[j + 1]
        isfinite(da) && isfinite(db) || continue
        da == 0.0 && push!(stationary, grid[j])
        if signbit(da) != signbit(db)
            root = _bracket_root(e -> _dpdeta(pr, e), grid[j], grid[j + 1];
                                 rtol=1.0e-13)
            root === nothing || push!(stationary, root)
        end
    end
    for j in 2:(length(grid) - 1)
        left, center, right = derivative[j - 1], derivative[j], derivative[j + 1]
        if isfinite(left) && isfinite(center) && isfinite(right) &&
           center >= 0.0 && left > center && right > center
            minimum_eta, minimum_derivative =
                _minimum(e -> _dpdeta(pr, e), grid[j - 1], grid[j + 1])
            if isfinite(minimum_derivative) && minimum_derivative < 0.0
                for (a, b) in ((grid[j - 1], minimum_eta),
                               (minimum_eta, grid[j + 1]))
                    root = _bracket_root(e -> _dpdeta(pr, e), a, b; rtol=1.0e-13)
                    root === nothing || push!(stationary, root)
                end
            end
        end
    end
    sort!(stationary)
    points = [0.0]
    for eta in stationary
        if eta > points[end] + 1.0e-12 && eta < ETA_MAX - 1.0e-12
            push!(points, eta)
        end
    end
    push!(points, ETA_MAX)
    branches = NTuple{4,Float64}[]
    for j in 1:(length(points) - 1)
        a, b = points[j], points[j + 1]
        mid = (a + b) / 2.0
        pa, pb = _eta_pressure(pr, a), _eta_pressure(pr, b)
        if isfinite(pa) && isfinite(pb) && pb > pa && _dpdeta(pr, mid) > 0.0
            push!(branches, (a, b, pa, pb))
        end
    end
    return branches
end

function _density_roots(pr, P, branches)
    roots = NamedTuple[]
    for (a, b, pa, pb) in branches
        pa <= P <= pb || continue
        eta = if P == pa
            a
        elseif P == pb
            b
        elseif a == 0.0
            # Log density resolves dilute roots without an absolute-density
            # cutoff, including very small saturation pressures.
            upper = log(b)
            lower = min(log(P) - log(R * pr.T / pr.alpha) - 8.0, upper - 4.0)
            lower = max(lower, log(floatmin(Float64)))
            root = _bracket_root(u -> _eta_pressure(pr, exp(u)) - P, lower, upper;
                                 atol=8.0 * eps(Float64))
            root === nothing ? nothing : exp(root)
        else
            _bracket_root(e -> _eta_pressure(pr, e) - P, a, b)
        end
        eta === nothing && continue
        eta > 0.0 || continue
        rho = eta / pr.alpha
        terms = _eta_terms(pr, eta)
        calculated_pressure = R * pr.T * rho * terms.Z
        # Pressure-derived Z remains positive at low-pressure liquid roots,
        # where the EOS pressure involves cancellation of large terms.
        Z = P / (R * pr.T * rho)
        if isfinite(rho) && isfinite(terms.a) && isfinite(Z) && Z > 0.0
            push!(roots, (eta=eta, rho=rho, a=terms.a, Z=Z,
                          Z_eos=terms.Z, P_eos=calculated_pressure))
        end
    end
    sort!(roots, by=r -> r.rho)
    return roots
end

_root_ok(root, P) =
    isfinite(root.P_eos) && abs(root.P_eos - P) <= max(5.0e-5, 1.0e-8 * P)

_gibbs(root) = root.a + root.Z - 1.0 - log(root.Z)

function _select_root(roots, phase)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    return roots[argmin([_gibbs(root) for root in roots])]
end

function _chemical_potentials(T, rho, x, p, a, Z)
    h = 1.0e-20
    xc = ComplexF64.(x)
    derivatives = zeros(length(x))
    for i in eachindex(x)
        xc[i] = complex(x[i], h)
        pr = _prepare(T, xc, p)
        derivatives[i] = imag(_eta_terms(pr, rho * pr.alpha).a) / h
        xc[i] = complex(x[i], 0.0)
    end
    weighted = sum(x[i] * derivatives[i] for i in eachindex(x))
    mu = [a + Z - 1.0 + derivatives[i] - weighted for i in eachindex(x)]
    lnphi = mu .- log(Z)
    return mu, lnphi
end

function _temperature_derivative(T, rho, x, p)
    h = 1.0e-20 * max(T, 1.0)
    pr = _prepare(complex(T, h), x, p)
    return imag(_eta_terms(pr, rho * pr.alpha).a) / h
end

function _failed_state(n, reason)
    return (rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n), converged=false, reason=reason)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at specified molar density. Returns pressure in Pa,
the actual compressibility factor Z, and residual molar Helmholtz energy.
Zero density is supported as the vacuum limit. Packing fractions >= 1
are outside the model domain.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(p.m))
    pr = _check_prepared(_prepare(T, xv, p))
    eta = rho * pr.alpha
    eta < 1.0 || throw(DomainError(eta, "packing fraction must be below one"))
    terms = _eta_terms(pr, eta)
    P = rho * R * T * terms.Z
    A = R * T * terms.a
    return (P_Pa=P, Z=terms.Z, Ares_J_mol=A,
            converged=isfinite(P) && isfinite(terms.Z) && isfinite(A))
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable density root. `phase` is "vapor", "liquid",
or "stable"; stable selects minimum molar Gibbs energy among homogeneous
roots at the supplied composition.

Ares and Sres compare with ideal gas at the same T and molar density.
Hres compares with ideal-gas enthalpy at the same T. lnphi uses the
same-T, same-pressure ideal-gas fugacity convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    xv = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    pr = _check_prepared(_prepare(T, xv, p))
    roots = _density_roots(pr, P, _mechanical_branches(pr))
    root = _select_root(roots, phase_name)
    root === nothing && return _failed_state(n, "no mechanically stable density root")
    _root_ok(root, P) ||
        return _failed_state(n, "density root does not reproduce the requested pressure")

    mu, lnphi = _chemical_potentials(T, root.rho, xv, p, root.a, root.Z)
    da_dT = _temperature_derivative(T, root.rho, xv, p)
    A = R * T * root.a
    U = -R * T^2 * da_dT
    H = U + R * T * (root.Z - 1.0)
    S = U / T - R * root.a
    finite = all(isfinite, lnphi) && all(isfinite, (A, U, H, S))
    finite || return _failed_state(n, "nonfinite thermodynamic derivative")
    average_mass = sum(xv[i] * masses[i] for i in eachindex(xv)) * 1.0e-3
    return (T_K=T, P_Pa=P, rho_mol_m3=root.rho,
            rho_mass_kg_m3=root.rho * average_mass,
            Z=root.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Ures_J_mol=U,
            Sres_TP_J_mol_K=S + R * log(root.Z),
            mu_res_RT=mu, lnphi=lnphi, phi=exp.(lnphi),
            eta=root.eta, pressure_residual_Pa=root.P_eos - P,
            phase=phase_name, converged=true)
end

# Parameterized pure-fluid saturation, used only to initialize binary VLE
# and to handle exact pure endpoints.
function _pure_saturation(T, p, component)
    pure = Parameters([p.m[component]], [p.sigma[component]],
                      [p.epsilon[component]], zeros(1, 1))
    pr = _prepare(T, [1.0], pure)
    branches = _mechanical_branches(pr)
    length(branches) >= 2 || return nothing
    vapor_maximum = first(branches)[4]
    liquid_minimum = last(branches)[3]
    vapor_maximum > 0.0 || return nothing
    upper = vapor_maximum * (1.0 - 1.0e-9)
    lower = max(upper * exp(-500.0), 100.0 * floatmin(Float64))
    if liquid_minimum > 0.0
        lower = max(lower, liquid_minimum * (1.0 + 1.0e-9))
    end
    lower < upper || return nothing
    function difference(logP)
        roots = _density_roots(pr, exp(logP), branches)
        length(roots) >= 2 || return NaN
        return _gibbs(last(roots)) - _gibbs(first(roots))
    end
    logP = _bracket_root(difference, log(lower), log(upper);
                         rtol=1.0e-12, atol=1.0e-11)
    logP === nothing && return nothing
    P = exp(logP)
    roots = _density_roots(pr, P, branches)
    length(roots) >= 2 || return nothing
    liquid, vapor = last(roots), first(roots)
    _root_ok(liquid, P) && _root_ok(vapor, P) || return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-7) || return nothing
    abs(_gibbs(liquid) - _gibbs(vapor)) <= 2.0e-8 || return nothing
    return (P=P, liquid=liquid, vapor=vapor)
end

function _logistic(z)
    if z >= 0.0
        e = exp(-z)
        y = [1.0 / (1.0 + e), e / (1.0 + e)]
        logs = [-log1p(e), -z - log1p(e)]
    else
        e = exp(z)
        y = [e / (1.0 + e), 1.0 / (1.0 + e)]
        logs = [z - log1p(e), -log1p(e)]
    end
    return y, logs
end

_logsum2(a, b) = max(a, b) + log1p(exp(-abs(a - b)))

function _bubble_residual(logP, z, T, p, x, liquid_prepared, liquid_branches)
    isfinite(logP) && isfinite(z) && abs(z) < 700.0 || return nothing
    P = exp(logP)
    isfinite(P) && P > 0.0 || return nothing
    y, logy = _logistic(z)
    vapor_prepared = _prepare(T, y, p)
    liquid_roots = _density_roots(liquid_prepared, P, liquid_branches)
    vapor_roots = _density_roots(vapor_prepared, P,
                                 _mechanical_branches(vapor_prepared))
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    liquid, vapor = last(liquid_roots), first(vapor_roots)
    _, phil = _chemical_potentials(T, liquid.rho, x, p, liquid.a, liquid.Z)
    _, phiv = _chemical_potentials(T, vapor.rho, y, p, vapor.a, vapor.Z)
    f1 = log(x[1]) + phil[1] - logy[1] - phiv[1]
    f2 = log(x[2]) + phil[2] - logy[2] - phiv[2]
    isfinite(f1) && isfinite(f2) || return nothing
    return (f1=f1, f2=f2, P=P, y=y, liquid=liquid, vapor=vapor)
end

function _distinct_phases(result)
    return result.liquid.rho > result.vapor.rho * (1.0 + 1.0e-7) &&
           result.liquid.eta > result.vapor.eta + 1.0e-9
end

function _bubble_newton(P0, z0, T, p, x, liquid_prepared, liquid_branches)
    u, z = log(P0), z0
    residual(a, b) =
        _bubble_residual(a, b, T, p, x, liquid_prepared, liquid_branches)
    result = residual(u, z)
    result === nothing && return nothing
    for iteration in 1:55
        norm = max(abs(result.f1), abs(result.f2))
        if norm <= 2.0e-9
            if _distinct_phases(result) &&
               _root_ok(result.liquid, result.P) && _root_ok(result.vapor, result.P)
                return result
            end
            return nothing
        end
        h = 2.0e-4
        up, um = residual(u + h, z), residual(u - h, z)
        zp, zm = residual(u, z + h), residual(u, z - h)
        any(r -> r === nothing, (up, um, zp, zm)) && return nothing
        a = (up.f1 - um.f1) / (2.0 * h)
        c = (up.f2 - um.f2) / (2.0 * h)
        b = (zp.f1 - zm.f1) / (2.0 * h)
        d = (zp.f2 - zm.f2) / (2.0 * h)
        determinant = a * d - b * c
        isfinite(determinant) &&
            abs(determinant) > 1.0e-14 * max(1.0, abs(a * d) + abs(b * c)) ||
            return nothing
        du = (-d * result.f1 + b * result.f2) / determinant
        dz = (c * result.f1 - a * result.f2) / determinant
        scale = max(1.0, abs(du) / 2.0, abs(dz) / 4.0)
        du /= scale
        dz /= scale
        accepted = false
        for backtrack in 0:14
            step = 0.5^backtrack
            trial = residual(u + step * du, z + step * dz)
            trial === nothing && continue
            trialnorm = max(abs(trial.f1), abs(trial.f2))
            if trialnorm < norm * (1.0 - 1.0e-4 * step) || trialnorm <= 2.0e-9
                u += step * du
                z += step * dz
                result = trial
                accepted = true
                break
            end
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(reason)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, reason=reason)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from equality of both component fugacities.
The solution must have distinct mechanically stable liquid and vapor
densities. Exact pure endpoints use pure-fluid saturation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)
    liquid_prepared = _check_prepared(_prepare(T, x, p))
    liquid_branches = _mechanical_branches(liquid_prepared)
    isempty(liquid_branches) &&
        return _failed_bubble("no mechanically stable liquid density interval")

    if x[1] == 0.0 || x[2] == 0.0
        component = x[1] == 0.0 ? 2 : 1
        saturation = _pure_saturation(T, p, component)
        saturation === nothing &&
            return _failed_bubble("no distinct pure-fluid saturation solution")
        return (P_Pa=saturation.P, y_vapor=copy(x),
                rho_liquid_mol_m3=saturation.liquid.rho,
                rho_vapor_mol_m3=saturation.vapor.rho, converged=true)
    end

    seeds = Tuple{Float64,Float64}[]
    pure1 = _pure_saturation(T, p, 1)
    pure2 = _pure_saturation(T, p, 2)
    if pure1 !== nothing && pure2 !== nothing
        P0 = x[1] * pure1.P + x[2] * pure2.P
        z0 = log(x[1]) + log(pure1.P) - log(x[2]) - log(pure2.P)
        push!(seeds, (P0, z0))
    end

    # Low-pressure liquid fugacities provide volatility estimates even when
    # one constituent is above its own critical temperature.
    pressure_scale = R * T / liquid_prepared.alpha
    probe_pressures = pressure_scale .* [1.0e-5, 1.0e-3, 0.01, 0.03, 0.08]
    if length(liquid_branches) >= 2
        overlap_high = first(liquid_branches)[4]
        overlap_low = max(0.0, last(liquid_branches)[3])
        if overlap_high > overlap_low
            append!(probe_pressures,
                    [overlap_low + f * (overlap_high - overlap_low)
                     for f in (0.05, 0.3, 0.7)])
        end
    end
    for Pprobe in probe_pressures
        isfinite(Pprobe) && Pprobe > 0.0 || continue
        roots = _density_roots(liquid_prepared, Pprobe, liquid_branches)
        isempty(roots) && continue
        liquid = last(roots)
        liquid.eta > 0.03 || continue
        _, lnphi = _chemical_potentials(T, liquid.rho, x, p, liquid.a, liquid.Z)
        l1 = log(x[1]) + lnphi[1] + log(Pprobe)
        l2 = log(x[2]) + lnphi[2] + log(Pprobe)
        logestimate = _logsum2(l1, l2)
        estimate = exp(logestimate)
        if isfinite(estimate) && estimate > 0.0 && isfinite(l1 - l2)
            push!(seeds, (estimate, l1 - l2))
            push!(seeds, (Pprobe, l1 - l2))
        end
    end

    for (P0, z0) in seeds
        result = _bubble_newton(P0, z0, T, p, x,
                                liquid_prepared, liquid_branches)
        result === nothing && continue
        y = result.y ./ sum(result.y)
        return (P_Pa=result.P, y_vapor=y,
                rho_liquid_mol_m3=result.liquid.rho,
                rho_vapor_mol_m3=result.vapor.rho,
                log_fugacity_residual=[result.f1, result.f2], converged=true)
    end
    return _failed_bubble("no distinct bubble solution converged; temperature may be outside the two-phase region")
end

end