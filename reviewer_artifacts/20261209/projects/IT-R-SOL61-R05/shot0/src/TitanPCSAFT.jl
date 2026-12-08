module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_AVOGADRO

const R = 8.31446261815324
const N_AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_AVOGADRO * 1.0e-30

# Rows correspond to powers eta^0 through eta^6. Columns are the
# constant, (mbar-1)/mbar, and (mbar-1)(mbar-2)/mbar^2 terms.
# Gross and Sadowski (2001), Table 1; retained from Cordier's source.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B_COEFF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# A local, first-order directional dual number. This differentiates
# the Helmholtz expression without finite-difference step selection,
# external packages, or mutable global state.
struct _D
    v::Float64
    d::Float64
end

Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d + b.d)
Base.:+(a::_D, b::Real) = _D(a.v + b, a.d)
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, -a.d)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d - b.d)
Base.:-(a::_D, b::Real) = _D(a.v - b, a.d)
Base.:-(a::Real, b::_D) = _D(a - b.v, -b.d)
Base.:*(a::_D, b::_D) = _D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_D, b::Real) = _D(a.v * b, a.d * b)
Base.:*(a::Real, b::_D) = b * a
Base.:/(a::_D, b::_D) = _D(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::_D, b::Real) = _D(a.v / b, a.d / b)
Base.:/(a::Real, b::_D) = _D(a / b.v, -(a / b.v) * b.d / b.v)
Base.:^(a::_D, n::Integer) = n == 0 ? _D(1.0, 0.0) :
    _D(a.v^n, n * a.v^(n - 1) * a.d)
Base.exp(a::_D) = _D(exp(a.v), exp(a.v) * a.d)
Base.log(a::_D) = _D(log(a.v), a.d / a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d / (1.0 + a.v))

function _positive(value, name)
    v = try
        Float64(value)
    catch
        throw(ArgumentError("$name must be a real scalar"))
    end
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function _vector(value, name)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    return try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must contain real numbers"))
    end
end

function _validate(T, x, m, sigma, epsilon, kij; masses=nothing)
    temp = _positive(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "segment counts")
    ss = _vector(sigma, "segment diameters")
    ee = _vector(epsilon, "segment energies")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(ArgumentError("parameter vectors must have the same length as composition"))
    all(v -> isfinite(v) && v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    for (values, name) in ((mm, "segment counts"), (ss, "diameters"), (ee, "energies"))
        all(v -> isfinite(v) && v > 0.0, values) ||
            throw(ArgumentError("$name must be finite and strictly positive"))
    end
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    K = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:n
            abs(K[i, j] - K[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    K = (K + transpose(K)) / 2.0
    for i in 1:n
        K[i, i] = 0.0
    end
    mass = nothing
    if masses !== nothing
        mass = _vector(masses, "molar masses")
        length(mass) == n || throw(ArgumentError("molar masses have an incorrect length"))
        all(v -> isfinite(v) && v > 0.0, mass) ||
            throw(ArgumentError("molar masses must be finite and strictly positive"))
    end
    return (T=temp, x=xx, m=mm, sigma=ss, epsilon=ee, kij=K, mass=mass)
end

# rho is mol/m^3. All lengths within this kernel are in angstrom;
# number density therefore is molecules/angstrom^3.
# The same expression accepts Float64 or the local directional dual.
function _core(T, rho, c, x=c.x)
    n = length(x)
    d = [c.sigma[i] * (1.0 - 0.12 * exp(-3.0 * c.epsilon[i] / T)) for i in 1:n]
    c0 = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        xm = x[i] * c.m[i]
        c0 = c0 + xm
        c1 = c1 + xm * d[i]
        c2 = c2 + xm * d[i]^2
        c3 = c3 + xm * d[i]^3
    end
    number = rho * NUMBER_DENSITY_FACTOR
    q = (pi / 6.0) * number
    eta = q * c3
    u = 1.0 - eta

    # Algebraically equivalent to the BMCSL Helmholtz expression.
    # Moment ratios cancel the powers of density before evaluation.
    # log1p and g-1 avoid loss of accuracy in the dilute limit.
    ahs = 3.0 * q * c1 * c2 / (c0 * u) +
          q * c2^3 / (c0 * c3 * u^2) +
          (c2^3 / (c0 * c3^2) - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * q * c1 * c2 / (c0 * u^2) +
          q^2 * c2^3 * (3.0 - eta) / (c0 * u^3)

    ahc = c0 * ahs
    zhc = c0 * zhs
    z2 = q * c2
    for i in 1:n
        halfd = d[i] / 2.0
        gm1 = eta / u + 3.0 * halfd * z2 / u^2 +
              2.0 * halfd^2 * z2^2 / u^3
        rhodg = eta / u^2 +
            halfd * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
            halfd^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        chain = x[i] * (c.m[i] - 1.0)
        ahc = ahc - chain * log1p(gm1)
        zhc = zhc - chain * rhodg / (1.0 + gm1)
    end

    f1 = (8.0 * eta - 2.0 * eta^2) / u^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u^2 * (2.0 - eta)^2)
    C1 = 1.0 / (1.0 + c0 * f1 + (1.0 - c0) * f2)
    C2 = -C1^2 * (
        c0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - c0) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u^3 * (2.0 - eta)^3)
    )

    w1 = (c0 - 1.0) / c0
    w2 = w1 * (c0 - 2.0) / c0
    I1 = 0.0
    I2 = 0.0
    J1 = 0.0
    J2 = 0.0
    for j in 7:-1:1
        aj = A_COEFF[j][1] + w1 * A_COEFF[j][2] + w2 * A_COEFF[j][3]
        bj = B_COEFF[j][1] + w1 * B_COEFF[j][2] + w2 * B_COEFF[j][3]
        I1 = I1 * eta + aj
        I2 = I2 * eta + bj
        J1 = J1 * eta + j * aj
        J2 = J2 * eta + j * bj
    end

    S1 = 0.0
    S2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = (c.sigma[i] + c.sigma[j]) / 2.0
        epsilonij = sqrt(c.epsilon[i] * c.epsilon[j]) * (1.0 - c.kij[i, j])
        eT = epsilonij / T
        prefactor = x[i] * x[j] * c.m[i] * c.m[j] * sigmaij^3
        S1 = S1 + prefactor * eT
        S2 = S2 + prefactor * eT^2
    end
    adisp = -2.0 * pi * number * I1 * S1 -
            pi * number * c0 * C1 * I2 * S2
    zdisp = -2.0 * pi * number * J1 * S1 -
            pi * number * c0 * (C1 * J2 + C2 * eta * I2) * S2
    return ahc + adisp, 1.0 + zhc + zdisp
end

function _beta(T, c)
    v = 0.0
    for i in eachindex(c.x)
        di = c.sigma[i] * (1.0 - 0.12 * exp(-3.0 * c.epsilon[i] / T))
        v += c.x[i] * c.m[i] * di^3
    end
    beta = (pi / 6.0) * NUMBER_DENSITY_FACTOR * v
    isfinite(beta) && beta > 0.0 ||
        throw(ArgumentError("parameters produce an unrepresentable packing-volume scale"))
    return beta
end

# Both pressure and its exact packing-fraction derivative.
function _curve(T, eta, c, beta)
    density = _D(eta / beta, 1.0 / beta)
    _, Z = _core(T, density, c)
    p = R * T * density * Z
    return p.v, p.d
end

function _bisect_slope(T, left, right, c, beta)
    _, dl = _curve(T, left, c, beta)
    for _ in 1:65
        mid = (left + right) / 2.0
        _, dm = _curve(T, mid, c, beta)
        if dm == 0.0 || right - left <= 2.0e-14 * max(mid, 1.0e-6)
            return mid
        end
        if signbit(dm) == signbit(dl)
            left = mid
            dl = dm
        else
            right = mid
        end
    end
    return (left + right) / 2.0
end

# Locate spinodals first, so a narrow pressure crossing close to an
# extremum is bracketed even when no pressure-grid point lies on it.
function _topology(T, c)
    beta = _beta(T, c)
    grid = collect(exp.(range(log(1.0e-14), log(0.01); length=64)))
    append!(grid, collect(range(0.01, 0.85; length=601))[2:end])
    tail = [1.0 - 10.0^(-v) for v in
            range(log10(1.0 / 0.15), 9.0; length=90)]
    append!(grid, tail[2:end])
    spins = Float64[]
    previous = grid[1]
    _, dprevious = _curve(T, previous, c, beta)
    for eta in grid[2:end]
        _, derivative = _curve(T, eta, c, beta)
        if isfinite(derivative) && isfinite(dprevious)
            if derivative == 0.0
                push!(spins, eta)
            elseif dprevious != 0.0 && signbit(derivative) != signbit(dprevious)
                push!(spins, _bisect_slope(T, previous, eta, c, beta))
            end
        end
        previous = eta
        dprevious = derivative
    end
    sort!(spins)
    unique!(spins)
    return (beta=beta, spins=spins, eta_max=grid[end])
end

function _solve_pressure(T, P, left, right, c, beta)
    pl, _ = _curve(T, left, c, beta)
    pr, _ = _curve(T, right, c, beta)
    fl = pl - P
    fr = pr - P
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) || return NaN
    ideal = beta * P / (R * T)
    eta = left < ideal < right ? ideal : (left + right) / 2.0
    best = eta
    besterror = Inf
    for _ in 1:110
        p, dp = _curve(T, eta, c, beta)
        f = p - P
        if abs(f) < besterror
            best = eta
            besterror = abs(f)
        end
        abs(f) <= 1.0e-11 * max(P, 1.0) && return eta
        if signbit(f) == signbit(fl)
            left = eta
            fl = f
        else
            right = eta
            fr = f
        end
        right - left <= 2.0e-14 * max(abs(eta), 1.0e-10) && return best
        trial = eta - f / dp
        if !isfinite(trial) || !(left < trial < right)
            trial = (left + right) / 2.0
        end
        trial == eta && return best
        eta = trial
    end
    return best
end

function _root_record(T, P, eta, c, beta)
    isfinite(eta) && 0.0 < eta < 1.0 || return nothing
    p, dp = _curve(T, eta, c, beta)
    rho = eta / beta
    a, Z = _core(T, rho, c)
    isfinite(p) && isfinite(dp) && isfinite(a) && isfinite(Z) &&
        dp > 0.0 && Z > 0.0 || return nothing
    return (eta=eta, rho=rho, a=a, Z=Z, P=p,
            converged=abs(p - P) <= 2.0e-7 * max(P, 1.0))
end

function _all_roots(T, P, c, topology=_topology(T, c))
    beta = topology.beta
    ideal = beta * P / (R * T)
    lower = max(1.0e-280, min(1.0e-14, ideal * 1.0e-6))
    boundaries = vcat([lower], topology.spins, [topology.eta_max])
    roots = NamedTuple[]
    for i in 1:(length(boundaries) - 1)
        left, right = boundaries[i], boundaries[i + 1]
        pl, _ = _curve(T, left, c, beta)
        pr, _ = _curve(T, right, c, beta)
        fl, fr = pl - P, pr - P
        if isfinite(fl) && isfinite(fr) &&
           (fl == 0.0 || fr == 0.0 || signbit(fl) != signbit(fr))
            eta = _solve_pressure(T, P, left, right, c, beta)
            root = _root_record(T, P, eta, c, beta)
            if root !== nothing
                if isempty(roots) ||
                   abs(root.eta - roots[end].eta) > 1.0e-9 * max(root.eta, 1.0e-12)
                    push!(roots, root)
                end
            end
        end
    end
    sort!(roots; by=r -> r.rho)
    return roots
end

# Search the first increasing branch without constructing a whole
# composition-dependent topology on every vapor iteration.
function _vapor_root(T, P, c)
    beta = _beta(T, c)
    ideal = beta * P / (R * T)
    left = max(1.0e-280, min(1.0e-14, ideal * 1.0e-6))
    _, dl = _curve(T, left, c, beta)
    right = min(max(ideal * 0.5, left * 2.0), 1.0e-5)
    right = max(right, left * 2.0)
    for _ in 1:150
        p, dr = _curve(T, right, c, beta)
        if !isfinite(p) || !isfinite(dr)
            return nothing
        end
        if p >= P
            eta = _solve_pressure(T, P, left, right, c, beta)
            return _root_record(T, P, eta, c, beta)
        end
        if dl > 0.0 && dr <= 0.0
            peak = _bisect_slope(T, left, right, c, beta)
            ppeak, _ = _curve(T, peak, c, beta)
            ppeak > P || return nothing
            eta = _solve_pressure(T, P, left, peak, c, beta)
            return _root_record(T, P, eta, c, beta)
        end
        dr <= 0.0 && return nothing
        right >= 0.999999 && return nothing
        left = right
        dl = dr
        right = min(right * 1.6, 0.999999)
    end
    return nothing
end

function _liquid_root(T, P, c, topology)
    roots = _all_roots(T, P, c, topology)
    return isempty(roots) ? nothing : roots[end]
end

# Composition derivatives are unconstrained partial derivatives at
# fixed molecular (equivalently molar) density. Normalization is imposed
# by the chemical-potential projection, not inside the differentiated
# Helmholtz expression.
function _chemical(T, rho, c)
    a, Z = _core(T, rho, c)
    isfinite(a) && isfinite(Z) && Z > 0.0 || return nothing
    n = length(c.x)
    ax = zeros(n)
    for i in 1:n
        xd = [_D(c.x[j], i == j ? 1.0 : 0.0) for j in 1:n]
        ad, _ = _core(T, rho, c, xd)
        ax[i] = ad.d
    end
    projection = sum(c.x .* ax)
    mu = [a + Z - 1.0 + ax[i] - projection for i in 1:n]
    lnphi = mu .- log(Z)
    all(isfinite, lnphi) || return nothing
    return (a=a, Z=Z, mu=mu, lnphi=lnphi)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at fixed temperature and molar density.
Returns pressure in Pa, full compressibility factor Z, residual
Helmholtz energy in J/mol, and a convergence flag.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    c = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _positive(rho_mol_m3, "molar density")
    eta = _beta(c.T, c) * rho
    eta < 1.0 || throw(DomainError(eta, "packing fraction must be below one"))
    a, Z = _core(c.T, rho, c)
    P = rho * R * c.T * Z
    good = isfinite(P) && isfinite(Z) && isfinite(a)
    return (P_Pa=P, Z=Z, Ares_J_mol=R * c.T * a,
            eta=eta, converged=good)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density mechanical root for "vapor", the
highest-density root for "liquid", or the minimum homogeneous molar
Gibbs energy for "stable". Metastable liquid/vapor roots are allowed.

Ares and Sres use the ideal gas at the same T and density as reference.
Hres = RT * (-T * (dares/dT)_rho,x + Z - 1).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    c = _validate(T_K, x, m, sigma_A, epsilon_K, kij;
                  masses=molar_mass_g_mol)
    P = _positive(P_Pa, "pressure")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selection = lowercase(String(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    roots = _all_roots(c.T, P, c)
    isempty(roots) && return _failed_state(length(c.x), "No mechanical pressure root found")
    index = if selection == "vapor"
        1
    elseif selection == "liquid"
        length(roots)
    else
        argmin([r.a + r.Z - 1.0 - log(r.Z) for r in roots])
    end
    root = roots[index]
    ch = _chemical(c.T, root.rho, c)
    ch === nothing && return _failed_state(length(c.x), "Nonfinite chemical potentials")
    at, _ = _core(_D(c.T, 1.0), root.rho, c)
    Ares = R * c.T * ch.a
    Hres = R * c.T * (-c.T * at.d + ch.Z - 1.0)
    Sres = -R * (ch.a + c.T * at.d)
    mean_mass = sum(c.x .* c.mass) * 1.0e-3
    good = root.converged && isfinite(Ares) && isfinite(Hres) && isfinite(Sres)
    return (rho_mol_m3=root.rho, rho_kg_m3=root.rho * mean_mass,
            Z=ch.Z, Ares_J_mol=Ares, Hres_J_mol=Hres,
            Sres_J_mol_K=Sres, lnphi=ch.lnphi,
            Sres_at_P_J_mol_K=Sres + R * log(ch.Z),
            Gres_J_mol=R * c.T * sum(c.x .* ch.lnphi),
            eta=root.eta, P_calculated_Pa=root.P,
            mechanical_root_count=length(roots),
            converged=good,
            message=good ? "Converged" : "Pressure or thermal calculation did not converge")
end

function _logsumexp(v)
    vmax = maximum(v)
    return vmax + log(sum(exp.(v .- vmax)))
end

function _binary_y(u)
    if u >= 0.0
        e = exp(-u)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(u)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

_with_x(c, x) = (T=c.T, x=x, m=c.m, sigma=c.sigma,
                 epsilon=c.epsilon, kij=c.kij, mass=c.mass)

function _single(c, i)
    mass = c.mass === nothing ? nothing : [c.mass[i]]
    return (T=c.T, x=[1.0], m=[c.m[i]], sigma=[c.sigma[i]],
            epsilon=[c.epsilon[i]], kij=zeros(1, 1), mass=mass)
end

function _pure_gap(T, P, c, topology)
    roots = _all_roots(T, P, c, topology)
    length(roots) >= 2 || return nothing
    v, l = roots[1], roots[end]
    l.rho > v.rho * (1.0 + 1.0e-6) || return nothing
    g = (l.a + l.Z - 1.0 - log(l.Z)) -
        (v.a + v.Z - 1.0 - log(v.Z))
    isfinite(g) || return nothing
    return (gap=g, liquid=l, vapor=v)
end

# Pure saturation is calculated from the EOS, including for binary
# initial guesses and composition endpoints.
function _pure_saturation(T, c)
    topology = _topology(T, c)
    length(topology.spins) >= 2 || return nothing
    pmax, _ = _curve(T, topology.spins[1], c, topology.beta)
    pmin, _ = _curve(T, topology.spins[end], c, topology.beta)
    scale = R * T / topology.beta
    pmax > 0.0 || return nothing
    low = max(scale * 1.0e-14, pmin > 0.0 ? pmin * (1.0 + 1.0e-8) : 0.0)
    high = pmax * (1.0 - 1.0e-8)
    0.0 < low < high || return nothing
    gl = _pure_gap(T, low, c, topology)
    gh = _pure_gap(T, high, c, topology)
    for _ in 1:20
        gl !== nothing && gl.gap >= 0.0 && break
        pmin > 0.0 && break
        low *= 0.01
        gl = _pure_gap(T, low, c, topology)
    end
    gl === nothing && return nothing
    gh === nothing && return nothing
    gl.gap >= 0.0 && gh.gap <= 0.0 || return nothing
    ll, lh = log(low), log(high)
    best = nothing
    P = NaN
    for _ in 1:90
        lp = (ll + lh) / 2.0
        P = exp(lp)
        g = _pure_gap(T, P, c, topology)
        g === nothing && return nothing
        best = g
        abs(g.gap) < 1.0e-10 && break
        if g.gap > 0.0
            ll = lp
        else
            lh = lp
        end
        lh - ll < 2.0e-12 && break
    end
    best !== nothing && abs(best.gap) < 2.0e-7 &&
        best.liquid.converged && best.vapor.converged || return nothing
    return (P=P, liquid=best.liquid, vapor=best.vapor)
end

function _bubble_residual(T, lp, u, c, topology)
    isfinite(lp) && isfinite(u) && abs(u) < 700.0 || return nothing
    P = exp(lp)
    isfinite(P) && P > 0.0 || return nothing
    y = _binary_y(u)
    all(v -> v > 0.0, y) || return nothing
    l = _liquid_root(T, P, c, topology)
    l === nothing && return nothing
    vc = _with_x(c, y)
    v = _vapor_root(T, P, vc)
    v === nothing && return nothing
    l.converged && v.converged || return nothing
    # Exclude the ever-present homogeneous/trivial solution.
    l.rho > v.rho * (1.0 + 1.0e-6) || return nothing
    cl = _chemical(T, l.rho, c)
    cv = _chemical(T, v.rho, vc)
    (cl === nothing || cv === nothing) && return nothing
    F = log.(c.x) .+ cl.lnphi .- log.(y) .- cv.lnphi
    all(isfinite, F) || return nothing
    return (F=F, P=P, y=y, liquid=l, vapor=v,
            lnphi_liquid=cl.lnphi, lnphi_vapor=cv.lnphi)
end

function _jac_column(T, lp, u, c, topology, base, column)
    h = 1.0e-4
    plus = column == 1 ?
        _bubble_residual(T, lp + h, u, c, topology) :
        _bubble_residual(T, lp, u + h, c, topology)
    minus = column == 1 ?
        _bubble_residual(T, lp - h, u, c, topology) :
        _bubble_residual(T, lp, u - h, c, topology)
    if plus !== nothing && minus !== nothing
        return (plus.F .- minus.F) ./ (2.0 * h)
    elseif plus !== nothing
        return (plus.F .- base.F) ./ h
    elseif minus !== nothing
        return (base.F .- minus.F) ./ h
    end
    return nothing
end

function _attempt_bubble(T, lp, u, c, topology)
    state = _bubble_residual(T, lp, u, c, topology)
    state === nothing && return nothing
    for iteration in 1:75
        maximum(abs.(state.F)) < 2.0e-9 &&
            return (state=state, iterations=iteration)
        jp = _jac_column(T, lp, u, c, topology, state, 1)
        ju = _jac_column(T, lp, u, c, topology, state, 2)
        steps = Tuple{Float64, Float64}[]
        if jp !== nothing && ju !== nothing
            det = jp[1] * ju[2] - jp[2] * ju[1]
            if isfinite(det) && abs(det) > 1.0e-12
                dp = (-state.F[1] * ju[2] + state.F[2] * ju[1]) / det
                du = (-jp[1] * state.F[2] + jp[2] * state.F[1]) / det
                if isfinite(dp) && isfinite(du)
                    limiter = max(1.0, abs(dp) / 1.5, abs(du) / 3.0)
                    push!(steps, (dp / limiter, du / limiter))
                end
            end
        end
        # Successive substitution gives an independent fallback direction.
        dp = _logsumexp(log.(state.y) .+ state.F)
        du = state.F[1] - state.F[2]
        limiter = max(1.0, abs(dp) / 1.0, abs(du) / 2.0)
        push!(steps, (dp / limiter, du / limiter))
        oldnorm = sum(abs2, state.F)
        accepted = false
        for (dp, du) in steps
            weight = 1.0
            for _ in 1:16
                candidate = _bubble_residual(T, lp + weight * dp,
                                             u + weight * du, c, topology)
                if candidate !== nothing && sum(abs2, candidate.F) < oldnorm
                    lp += weight * dp
                    u += weight * du
                    state = candidate
                    accepted = true
                    break
                end
                weight *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _inner_vapor(T, lp, u, c, topology)
    for _ in 1:100
        state = _bubble_residual(T, lp, u, c, topology)
        state === nothing && return nothing
        difference = state.F[1] - state.F[2]
        if abs(difference) < 2.0e-9
            value = _logsumexp(log.(state.y) .+ state.F)
            return (state=state, value=value, u=u)
        end
        u += clamp(0.65 * difference, -2.0, 2.0)
        abs(u) < 690.0 || return nothing
    end
    return nothing
end

function _failed_bubble(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_result(answer)
    s = answer.state
    return (P_Pa=s.P, y_vapor=s.y ./ sum(s.y),
            rho_liquid_mol_m3=s.liquid.rho,
            rho_vapor_mol_m3=s.vapor.rho,
            lnphi_liquid=s.lnphi_liquid,
            lnphi_vapor=s.lnphi_vapor,
            fugacity_log_residual=maximum(abs.(s.F)),
            iterations=answer.iterations, converged=true, message="Converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary liquid-vapor equilibrium with explicit
parameters. Pressure and vapor composition are unknown. A pure fluid
or a binary composition endpoint is also accepted.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    c = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                  masses=molar_mass_g_mol)
    T = c.T
    n = length(c.x)
    if n == 1 || any(==(0.0), c.x)
        active = argmax(c.x)
        pure = _pure_saturation(T, _single(c, active))
        pure === nothing &&
            return _failed_bubble(n, "No distinct pure-fluid saturation solution found")
        return (P_Pa=pure.P, y_vapor=copy(c.x),
                rho_liquid_mol_m3=pure.liquid.rho,
                rho_vapor_mol_m3=pure.vapor.rho,
                converged=true, message="Converged")
    end

    topology = _topology(T, c)
    scale = R * T / topology.beta
    pmin = isempty(topology.spins) ? 0.0 :
        first(_curve(T, topology.spins[end], c, topology.beta))
    baseline = max(scale * 1.0e-9, pmin > 0.0 ? pmin * 1.001 : 0.0)

    volatility = log.(c.x) .- 2.0 .* c.m .* c.epsilon ./ T
    yguess = exp.(volatility .- _logsumexp(volatility))
    uguess = log(yguess[1]) - log(yguess[2])
    Pguess = baseline

    saturation = [_pure_saturation(T, _single(c, i)) for i in 1:2]
    if all(s -> s !== nothing, saturation)
        weights = [c.x[i] * saturation[i].P for i in 1:2]
        Pguess = sum(weights)
        yguess = weights ./ Pguess
        uguess = log(yguess[1]) - log(yguess[2])
    else
        l = _liquid_root(T, baseline, c, topology)
        if l !== nothing
            ch = _chemical(T, l.rho, c)
            if ch !== nothing
                logweights = log.(c.x) .+ ch.lnphi
                estimate = log(baseline) + _logsumexp(logweights)
                if isfinite(estimate) && estimate < log(floatmax(Float64))
                    Pguess = exp(estimate)
                    yguess = exp.(logweights .- _logsumexp(logweights))
                    uguess = log(yguess[1]) - log(yguess[2])
                end
            end
        end
    end

    if !(isfinite(Pguess) && Pguess > 0.0)
        Pguess = max(baseline, scale * 0.01)
    end
    pressure_seeds = unique([Pguess, Pguess * 0.5, Pguess * 2.0,
                             Pguess * 0.1, Pguess * 0.01,
                             max(baseline, scale * 0.01),
                             max(baseline, scale * 0.1)])
    u_seeds = unique([uguess,
                      log(c.x[1]) - log(c.x[2]),
                      c.m[1] * c.epsilon[1] <= c.m[2] * c.epsilon[2] ?
                          log(99.0) : -log(99.0)])
    for seed in pressure_seeds, u in u_seeds
        isfinite(seed) && seed > 0.0 || continue
        answer = _attempt_bubble(T, log(seed), u, c, topology)
        answer !== nothing && return _bubble_result(answer)
    end

    # Fallback: normalize K*x at each pressure, bracket sum(K*x)=1,
    # then refine pressure in logarithmic coordinates.
    low = max(scale * 1.0e-12, pmin > 0.0 ? pmin * 1.00001 : 0.0)
    high = max(scale * 1.5, Pguess * 4.0)
    if isfinite(low) && isfinite(high) && 0.0 < low < high
        previous = nothing
        previous_lp = NaN
        u = uguess
        grid = collect(range(log(low), log(high); length=72))
        push!(grid, log(Pguess))
        sort!(grid)
        unique!(grid)
        for lp in grid
            inner = _inner_vapor(T, lp, u, c, topology)
            if inner === nothing
                continue
            end
            u = inner.u
            if abs(inner.value) < 2.0e-9
                return _bubble_result((state=inner.state, iterations=0))
            end
            if previous !== nothing && signbit(previous.value) != signbit(inner.value)
                left, right = previous_lp, lp
                leftvalue = previous.value
                middle = inner
                for iteration in 1:75
                    mid = (left + right) / 2.0
                    candidate = _inner_vapor(T, mid, middle.u, c, topology)
                    candidate === nothing && break
                    middle = candidate
                    if abs(candidate.value) < 2.0e-9
                        return _bubble_result((state=candidate.state, iterations=iteration))
                    end
                    if signbit(candidate.value) == signbit(leftvalue)
                        left = mid
                        leftvalue = candidate.value
                    else
                        right = mid
                    end
                end
                answer = _attempt_bubble(T, log(middle.state.P),
                                         middle.u, c, topology)
                answer !== nothing && return _bubble_result(answer)
            end
            previous = inner
            previous_lp = lp
        end
    end
    return _failed_bubble(2, "No distinct, converged binary bubble point found")
end

end # module