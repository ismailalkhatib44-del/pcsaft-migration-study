module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Index j corresponds to power j-1.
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

# A small forward differentiation scalar. Coordinates are molar density,
# temperature, and the two independent, unconstrained mole-fraction entries.
# Composition normalization occurs only at the public input boundary.
struct _D
    v::Float64
    d::NTuple{4,Float64}
end

const ZERO_GRADIENT = (0.0, 0.0, 0.0, 0.0)
_D(v::Real) = _D(Float64(v), ZERO_GRADIENT)
_seed(v, j) = _D(Float64(v), ntuple(i -> i == j ? 1.0 : 0.0, 4))

Base.:+(a::_D, b::_D) = _D(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4))
Base.:+(a::_D, b::Real) = _D(a.v + Float64(b), a.d)
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, ntuple(i -> -a.d[i], 4))
Base.:-(a::_D, b::_D) = _D(a.v - b.v, ntuple(i -> a.d[i] - b.d[i], 4))
Base.:-(a::_D, b::Real) = a + (-b)
Base.:-(a::Real, b::_D) = _D(a) - b

Base.:*(a::_D, b::_D) =
    _D(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4))
Base.:*(a::_D, b::Real) =
    _D(a.v * Float64(b), ntuple(i -> a.d[i] * Float64(b), 4))
Base.:*(a::Real, b::_D) = b * a

function Base.:/(a::_D, b::_D)
    v = a.v / b.v
    return _D(v, ntuple(i -> (a.d[i] - v * b.d[i]) / b.v, 4))
end
Base.:/(a::_D, b::Real) =
    _D(a.v / Float64(b), ntuple(i -> a.d[i] / Float64(b), 4))
Base.:/(a::Real, b::_D) = _D(a) / b
Base.inv(a::_D) = 1.0 / a

function Base.:^(a::_D, n::Integer)
    n == 0 && return _D(1.0)
    n == 1 && return a
    n < 0 && return inv(a ^ (-n))
    v = a.v ^ n
    f = n * a.v ^ (n - 1)
    return _D(v, ntuple(i -> f * a.d[i], 4))
end
Base.literal_pow(::typeof(^), a::_D, ::Val{p}) where {p} = a ^ p

function Base.exp(a::_D)
    v = exp(a.v)
    return _D(v, ntuple(i -> v * a.d[i], 4))
end
Base.log(a::_D) = _D(log(a.v), ntuple(i -> a.d[i] / a.v, 4))
Base.log1p(a::_D) = _D(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), 4))

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be a real scalar"))
    w = Float64(v)
    isfinite(w) && w > 0.0 ||
        throw(DomainError(v, "$label must be finite and positive"))
    return w
end

function _vector(v, label)
    v isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    return Float64.(collect(v))
end

function _parameters(x, m, sigma, epsilon, kij; mass=nothing)
    mv = _vector(m, "m")
    n = length(mv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    xv = _vector(x, "x")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    length(xv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    all(isfinite, xv) && all(z -> z >= 0.0, xv) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sx = sum(xv)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one within 1e-8"))
    xv ./= sx
    for (v, label) in ((mv, "m"), (sv, "sigma_A"), (ev, "epsilon_K"))
        all(z -> isfinite(z) && z > 0.0, v) ||
            throw(ArgumentError("$label entries must be finite and positive"))
    end
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <=
                1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kv[i, j] + kv[j, i]) / 2.0
            kv[i, j] = v
            kv[j, i] = v
        end
    end
    massv = Float64[]
    if mass !== nothing
        massv = _vector(mass, "molar_mass_g_mol")
        length(massv) == n ||
            throw(DimensionMismatch("molar mass must have n entries"))
        all(z -> isfinite(z) && z > 0.0, massv) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end
    return (x=xv, m=mv, sigma=sv, epsilon=ev, kij=kv, mass=massv)
end

# Temperature/composition information is cached for density searches.
# This function also works with differentiation scalars.
function _isotherm(T, x, p)
    n = length(p.m)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    mb = 0.0
    c0 = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        w = x[i] * p.m[i]
        mb += w
        c0 += w
        c1 += w * d[i]
        c2 += w * d[i]^2
        c3 += w * d[i]^3
    end
    c = ((pi / 6.0) * c0, (pi / 6.0) * c1,
         (pi / 6.0) * c2, (pi / 6.0) * c3)
    u = (mb - 1.0) / mb
    v = u * (mb - 2.0) / mb
    aa = [A0[j] + u * A1[j] + v * A2[j] for j in 1:7]
    bb = [B0[j] + u * B1[j] + v * B2[j] for j in 1:7]
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1.0 - p.kij[i, j])
        et = eij / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += w * et
        s2 += w * et^2
    end
    return (T=T, x=x, m=p.m, d=d, c=c, mb=mb, aa=aa, bb=bb,
            s1=s1, s2=s2, scale=R * T / (NUMBER_DENSITY_FACTOR * c[4]))
end

function _check_isotherm(q)
    all(z -> isfinite(z) && z > 0.0, q.c) &&
        isfinite(q.scale) && q.scale > 0.0 &&
        isfinite(q.s1) && isfinite(q.s2) &&
        all(isfinite, q.aa) && all(isfinite, q.bb) ||
        throw(DomainError(q.T, "parameters overflow the numerical range"))
    return q
end

# Return I and d(eta*I)/deta using two Horner evaluations.
function _polynomial(a, eta)
    v = a[7]
    w = 7.0 * a[7]
    for j in 6:-1:1
        v = v * eta + a[j]
        w = w * eta + j * a[j]
    end
    return v, w
end

function _compressibility_terms(eta, mb)
    om = 1.0 - eta
    den = om * (2.0 - eta)
    f = 1.0 + mb * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mb) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) / den^2
    c1 = 1.0 / f
    fp = mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mb) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / den^3
    return c1, -c1^2 * fp
end

function _contact(eta, r, c2, di)
    om = 1.0 - eta
    h = di / 2.0
    return 1.0 / om + h * 3.0 * r * c2 / om^2 +
           h^2 * 2.0 * r^2 * c2^2 / om^3
end

# Residual dimensionless Helmholtz energy, Ares/(nRT).
# Factoring zeta_n = r*c_n removes all divisions by density and yields
# a regular zero-density limit.
function _a_eta(eta, q)
    c0, c1, c2, c3 = q.c
    r = eta / c3
    om = 1.0 - eta
    ahs = 3.0 * r * c1 * c2 / (c0 * om) +
          r * c2^3 / (c0 * c3 * om^2) +
          (c2^3 / (c0 * c3^2) - 1.0) * log1p(-eta)
    ahc = q.mb * ahs
    for i in eachindex(q.m)
        g = _contact(eta, r, c2, q.d[i])
        ahc -= q.x[i] * (q.m[i] - 1.0) * log(g)
    end
    i1, unused1 = _polynomial(q.aa, eta)
    i2, unused2 = _polynomial(q.bb, eta)
    c_one, unused3 = _compressibility_terms(eta, q.mb)
    adisp = -2.0 * pi * r * i1 * q.s1 -
            pi * r * q.mb * c_one * i2 * q.s2
    return ahc + adisp
end

# Analytic pressure expression, Appendix A.25-A.31.
function _z_eta(eta, q)
    c0, c1, c2, c3 = q.c
    r = eta / c3
    om = 1.0 - eta
    zhs = eta / om +
          3.0 * r * c1 * c2 / (c0 * om^2) +
          r^2 * c2^3 * (3.0 - eta) / (c0 * om^3)
    zhc = q.mb * zhs
    for i in eachindex(q.m)
        h = q.d[i] / 2.0
        g = _contact(eta, r, c2, q.d[i])
        rgprime = eta / om^2 +
            h * (3.0 * r * c2 / om^2 + 6.0 * r * c2 * eta / om^3) +
            h^2 * (4.0 * r^2 * c2^2 / om^3 +
                   6.0 * r^2 * c2^2 * eta / om^4)
        zhc -= q.x[i] * (q.m[i] - 1.0) * rgprime / g
    end
    i1, di1 = _polynomial(q.aa, eta)
    i2, di2 = _polynomial(q.bb, eta)
    c_one, c_two = _compressibility_terms(eta, q.mb)
    zdisp = -2.0 * pi * r * di1 * q.s1 -
            pi * r * q.mb * (c_one * di2 + c_two * eta * i2) * q.s2
    return 1.0 + zhc + zdisp
end

_pressure_eta(eta, q) = q.scale * eta * _z_eta(eta, q)

function _pressure_slope(eta, q)
    e = _seed(eta, 1)
    v = _pressure_eta(e, q)
    return v.v, v.d[1]
end

function _bisect_zero(f, a, b)
    fa = f(a)
    fb = f(b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    for iteration in 1:90
        v = (a + b) / 2.0
        (v == a || v == b) && return v
        fv = f(v)
        fv == 0.0 && return v
        if signbit(fv) == signbit(fa)
            a, fa = v, fv
        else
            b, fb = v, fv
        end
    end
    return (a + b) / 2.0
end

# Locate pressure extrema before solving for density. Their intervals
# separate increasing and decreasing branches and avoid selecting an
# unstable middle root.
function _spinodals(q)
    grid = Float64[0.0]
    append!(grid, exp.(range(log(1.0e-13), log(ETA_LIMIT), length=160)))
    append!(grid, collect(range(0.0, ETA_LIMIT, length=281)))
    sort!(unique!(grid))
    roots = Float64[]
    previous_eta = grid[1]
    previous_d = _pressure_slope(previous_eta, q)[2]
    for eta in grid[2:end]
        derivative = _pressure_slope(eta, q)[2]
        if isfinite(previous_d) && isfinite(derivative)
            if derivative == 0.0
                push!(roots, eta)
            elseif previous_d != 0.0 && signbit(derivative) != signbit(previous_d)
                f(e) = _pressure_slope(e, q)[2]
                push!(roots, _bisect_zero(f, previous_eta, eta))
            end
        end
        previous_eta, previous_d = eta, derivative
    end
    sort!(roots)
    result = Float64[]
    for eta in roots
        if eta > 0.0 && eta < ETA_LIMIT &&
           (isempty(result) || abs(eta - result[end]) > 1.0e-12)
            push!(result, eta)
        end
    end
    return result
end

function _pressure_root(q, P, a, b)
    pa = _pressure_eta(a, q)
    pb = _pressure_eta(b, q)
    pa == P && return a, true
    pb == P && return b, true
    eta = a + (b - a) * (P - pa) / (pb - pa)
    if !(a < eta < b)
        eta = (a + b) / 2.0
    end
    # Absolute floor accounts for cancellation of attractive and repulsive
    # pressures in dense phases, especially near zero external pressure.
    tolerance = max(1.0e-10 * P, 2.0e-12 * q.scale)
    for iteration in 1:110
        pv, slope = _pressure_slope(eta, q)
        if isfinite(pv) && abs(pv - P) <= tolerance
            return eta, true
        end
        isfinite(pv) || return eta, false
        if pv < P
            a = eta
        else
            b = eta
        end
        candidate = eta - (pv - P) / slope
        if !isfinite(candidate) || !(a < candidate < b) || slope <= 0.0
            candidate = (a + b) / 2.0
        end
        candidate == eta && break
        eta = candidate
    end
    return eta, abs(_pressure_eta(eta, q) - P) <= 5.0 * tolerance
end

function _density_roots(q, P, spinodals=_spinodals(q))
    edges = [0.0; spinodals; ETA_LIMIT]
    roots = Float64[]
    for j in 1:(length(edges) - 1)
        a, b = edges[j], edges[j + 1]
        _pressure_slope((a + b) / 2.0, q)[2] > 0.0 || continue
        pa, pb = _pressure_eta(a, q), _pressure_eta(b, q)
        if isfinite(pa) && isfinite(pb) && pa <= P <= pb
            eta, ok = _pressure_root(q, P, a, b)
            if ok && eta > 0.0
                rho = eta / (q.c[4] * NUMBER_DENSITY_FACTOR)
                if isempty(roots) ||
                   abs(rho - roots[end]) > 1.0e-8 * max(rho, roots[end], 1.0e-12)
                    push!(roots, rho)
                end
            end
        end
    end
    return roots
end

function _partials(T, rho, x, p)
    td = _seed(T, 2)
    rd = _seed(rho, 1)
    xd = [_seed(x[i], i + 2) for i in eachindex(x)]
    q = _isotherm(td, xd, p)
    eta = rd * NUMBER_DENSITY_FACTOR * q.c[4]
    a = _a_eta(eta, q)
    return a
end

function _lnphi(T, P, rho, x, p)
    a = _partials(T, rho, x, p)
    Z = P / (rho * R * T)
    mean_derivative = 0.0
    for i in eachindex(x)
        mean_derivative += x[i] * a.d[i + 2]
    end
    return [a.v + Z - 1.0 - log(Z) + a.d[i + 2] - mean_derivative
            for i in eachindex(x)]
end

function _state_failure(P, n, message)
    return (P_Pa=P, rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_TP_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at specified molar density. All quantities
are SI except sigma_A, in angstrom. Zero density is accepted and returns
the exact ideal-gas limiting values. Negative density is rejected.
`converged` denotes a finite EOS evaluation, not phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(DomainError(rho, "density must be finite and nonnegative"))
    p = _parameters(x, m, sigma_A, epsilon_K, kij)
    q = _check_isotherm(_isotherm(T, p.x, p))
    eta = rho * NUMBER_DENSITY_FACTOR * q.c[4]
    isfinite(eta) && eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below closest packing"))
    a = _a_eta(eta, q)
    Z = _z_eta(eta, q)
    P = rho * R * T * Z
    ok = isfinite(P) && isfinite(Z) && isfinite(a)
    return (P_Pa=P, Z=Z, Ares_J_mol=R * T * a, eta=eta,
            converged=ok, message=ok ? "EOS evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
The first two select the lowest/highest mechanically stable density root.
"stable" minimizes homogeneous molar Gibbs energy at the supplied composition.

Ares is referenced to an ideal gas at the same T and density.
Hres uses the same-temperature ideal-gas reference.
Sres_J_mol_K uses the fixed-density ideal-gas entropy reference, matching
the supplied public table. Sres_TP_J_mol_K additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _parameters(x, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    q = _check_isotherm(_isotherm(T, p.x, p))
    roots = _density_roots(q, P)
    isempty(roots) &&
        return _state_failure(P, length(p.x), "no mechanically stable density root")
    if ph == "vapor"
        rho = first(roots)
    elseif ph == "liquid"
        rho = last(roots)
    else
        scores = [begin
            eta = r * NUMBER_DENSITY_FACTOR * q.c[4]
            z = P / (r * R * T)
            _a_eta(eta, q) + z - 1.0 - log(z)
        end for r in roots]
        rho = roots[argmin(scores)]
    end
    a = _partials(T, rho, p.x, p)
    Z = P / (rho * R * T)
    A = R * T * a.v
    H = R * T * (-T * a.d[2] + Z - 1.0)
    S = R * (-T * a.d[2] - a.v)
    STP = S + R * log(Z)
    GTP = R * T * (a.v + Z - 1.0 - log(Z))
    mean_derivative = sum(p.x[i] * a.d[i + 2] for i in eachindex(p.x))
    lnphi = [a.v + Z - 1.0 - log(Z) + a.d[i + 2] - mean_derivative
             for i in eachindex(p.x)]
    eta = rho * NUMBER_DENSITY_FACTOR * q.c[4]
    pcalc, slope = _pressure_slope(eta, q)
    ok = all(isfinite, (A, H, S, STP, GTP, Z)) && all(isfinite, lnphi) &&
         abs(pcalc - P) <= max(5.0e-8 * P, 1.0e-11 * q.scale)
    return (P_Pa=P, rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(p.x .* p.mass) / 1000.0,
            Z=Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Gres_TP_J_mol=GTP, lnphi=lnphi,
            eta=eta, density_root_count=length(roots),
            dP_drho_J_mol=slope * q.c[4] * NUMBER_DENSITY_FACTOR,
            converged=ok,
            message=ok ? "homogeneous density root converged" :
                         "homogeneous state failed numerical checks")
end

# Pure-component coexistence is used only to initialize the parameterized
# mixture solver and to handle binary-composition endpoints.
function _pure_saturation(T, p, component)
    x = zeros(length(p.m))
    x[component] = 1.0
    q = _check_isotherm(_isotherm(T, x, p))
    sp = _spinodals(q)
    length(sp) >= 2 || return nothing
    pmax = _pressure_eta(first(sp), q)
    pmin = _pressure_eta(last(sp), q)
    isfinite(pmax) && isfinite(pmin) && pmax > max(pmin, 0.0) ||
        return nothing
    lo = max(pmin + 1.0e-9 * max(abs(pmin), pmax), pmax * 1.0e-10)
    hi = pmax * (1.0 - 1.0e-9)
    0.0 < lo < hi || return nothing

    function delta(logP)
        P = exp(logP)
        roots = _density_roots(q, P, sp)
        length(roots) >= 2 || return nothing
        rv, rl = first(roots), last(roots)
        rl > rv * (1.0 + 1.0e-7) || return nothing
        el = rl * NUMBER_DENSITY_FACTOR * q.c[4]
        ev = rv * NUMBER_DENSITY_FACTOR * q.c[4]
        zl, zv = P / (rl * R * T), P / (rv * R * T)
        return _a_eta(el, q) + zl - 1.0 - log(zl) -
               (_a_eta(ev, q) + zv - 1.0 - log(zv))
    end

    bracket = nothing
    previous_logP = 0.0
    previous_f = 0.0
    have_previous = false
    for logP in range(log(lo), log(hi), length=65)
        f = delta(logP)
        if f === nothing || !isfinite(f)
            have_previous = false
            continue
        end
        if f == 0.0
            bracket = (logP, logP)
            break
        elseif have_previous && signbit(f) != signbit(previous_f)
            bracket = (previous_logP, logP)
            break
        end
        previous_logP, previous_f = logP, f
        have_previous = true
    end
    bracket === nothing && return nothing
    a, b = bracket
    if a != b
        fa = delta(a)
        for iteration in 1:85
            mid = (a + b) / 2.0
            fm = delta(mid)
            fm === nothing && return nothing
            if abs(fm) < 1.0e-11 || b - a < 1.0e-11
                a, b = mid, mid
                break
            end
            if signbit(fm) == signbit(fa)
                a, fa = mid, fm
            else
                b = mid
            end
        end
    end
    P = exp((a + b) / 2.0)
    roots = _density_roots(q, P, sp)
    length(roots) >= 2 || return nothing
    return (P=P, rhoL=last(roots), rhoV=first(roots))
end

function _vapor_composition(t)
    if t >= 0.0
        e = exp(-t)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(t)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_with_isotherms(T, P, x, y, p, ql, sl, qv, sv)
    isfinite(P) && P > 0.0 && all(z -> z > 0.0 && isfinite(z), y) ||
        return nothing
    lr = _density_roots(ql, P, sl)
    vr = _density_roots(qv, P, sv)
    isempty(lr) || isempty(vr) ? (return nothing) : nothing
    rl, rv = last(lr), first(vr)
    # Exclude the homogeneous solution and reversed phase assignments.
    rl > rv * (1.0 + 1.0e-7) || return nothing
    ll = _lnphi(T, P, rl, x, p)
    lv = _lnphi(T, P, rv, y, p)
    f = [log(x[i]) + ll[i] - log(y[i]) - lv[i] for i in 1:2]
    all(isfinite, f) || return nothing
    return (f=f, P=P, y=y, rhoL=rl, rhoV=rv, qv=qv, sv=sv)
end

function _bubble_eval(T, u, p, ql, sl)
    all(isfinite, u) && abs(u[1]) < 700.0 && abs(u[2]) < 700.0 ||
        return nothing
    P = exp(u[1])
    y = _vapor_composition(u[2])
    qv = _check_isotherm(_isotherm(T, y, p))
    sv = _spinodals(qv)
    return _bubble_with_isotherms(T, P, p.x, y, p, ql, sl, qv, sv)
end

function _difference(plus, minus, base, h)
    if plus !== nothing && minus !== nothing
        return ((plus.f[1] - minus.f[1]) / (2.0 * h),
                (plus.f[2] - minus.f[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.f[1] - base.f[1]) / h,
                (plus.f[2] - base.f[2]) / h)
    elseif minus !== nothing
        return ((base.f[1] - minus.f[1]) / h,
                (base.f[2] - minus.f[2]) / h)
    end
    return nothing
end

function _bubble_newton(T, seed, p, ql, sl)
    u = [seed[1], seed[2]]
    current = _bubble_eval(T, u, p, ql, sl)
    current === nothing && return nothing
    h = 1.0e-4
    for iteration in 1:65
        error = max(abs(current.f[1]), abs(current.f[2]))
        if error < 5.0e-8
            current.rhoL > current.rhoV * (1.0 + 1.0e-6) || return nothing
            return current
        end

        # Pressure differences reuse the vapor isotherm and its extrema.
        pp = _bubble_with_isotherms(T, exp(u[1] + h), p.x, current.y, p,
                                   ql, sl, current.qv, current.sv)
        pm = _bubble_with_isotherms(T, exp(u[1] - h), p.x, current.y, p,
                                   ql, sl, current.qv, current.sv)
        yp = _bubble_eval(T, [u[1], u[2] + h], p, ql, sl)
        ym = _bubble_eval(T, [u[1], u[2] - h], p, ql, sl)
        jp = _difference(pp, pm, current, h)
        jy = _difference(yp, ym, current, h)
        (jp === nothing || jy === nothing) && return nothing
        j11, j21 = jp
        j12, j22 = jy
        determinant = j11 * j22 - j12 * j21
        isfinite(determinant) &&
            abs(determinant) > 1.0e-12 *
                max(abs(j11 * j22) + abs(j12 * j21), 1.0e-12) ||
            return nothing
        f1, f2 = current.f
        du1 = (-j22 * f1 + j12 * f2) / determinant
        du2 = (j21 * f1 - j11 * f2) / determinant
        all(isfinite, (du1, du2)) || return nothing
        divisor = max(1.0, abs(du1) / 1.5, abs(du2) / 2.5)
        du1 /= divisor
        du2 /= divisor

        oldnorm = f1^2 + f2^2
        accepted = false
        alpha = 1.0
        for trial in 1:16
            candidate_u = [u[1] + alpha * du1, u[2] + alpha * du2]
            candidate = _bubble_eval(T, candidate_u, p, ql, sl)
            if candidate !== nothing
                norm = candidate.f[1]^2 + candidate.f[2]^2
                if norm < oldnorm * (1.0 - 1.0e-4 * alpha)
                    u = candidate_u
                    current = candidate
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

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            fugacity_log_residual=Inf, converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate binary isothermal vapor-liquid coexistence at a fixed liquid
composition. Solve both component fugacity equalities in log pressure and
vapor-composition log odds. Composition endpoints use pure saturation.

A successful result has distinct, mechanically stable liquid and vapor
densities. No finite bubble point is promised above the phase envelope.
Failure returns NaNs and converged=false; invalid inputs throw an error.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij;
                    mass=molar_mass_g_mol)
    length(p.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    if p.x[1] == 0.0 || p.x[2] == 0.0
        component = p.x[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(T, p, component)
        sat === nothing && return _bubble_failure("no pure-component coexistence found")
        return (P_Pa=sat.P, y_vapor=copy(p.x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                fugacity_log_residual=0.0, converged=true,
                message="composition endpoint: pure-component coexistence")
    end

    ql = _check_isotherm(_isotherm(T, p.x, p))
    sl = _spinodals(ql)
    sat1 = _pure_saturation(T, p, 1)
    sat2 = _pure_saturation(T, p, 2)
    seeds = Tuple{Float64,Float64}[]
    if sat1 !== nothing && sat2 !== nothing
        P0 = p.x[1] * sat1.P + p.x[2] * sat2.P
        t0 = log(p.x[1] * sat1.P) - log(p.x[2] * sat2.P)
        for factor in (1.0, 0.5, 2.0)
            push!(seeds, (log(P0 * factor), t0))
        end
    elseif sat1 !== nothing
        P0 = sat1.P / p.x[1]
        for factor in (1.0, 5.0, 20.0)
            push!(seeds, (log(P0 * factor), log(0.02 / 0.98)))
        end
    elseif sat2 !== nothing
        P0 = sat2.P / p.x[2]
        for factor in (1.0, 5.0, 20.0)
            push!(seeds, (log(P0 * factor), log(0.98 / 0.02)))
        end
    end

    # Parameter-derived starting guesses, not property correlations.
    tbase = clamp(log(p.x[1]) - log(p.x[2]) +
                  3.0 * (p.m[2] * p.epsilon[2] - p.m[1] * p.epsilon[1]) / T,
                  -25.0, 25.0)
    for fraction in (0.001, 0.01, 0.05, 0.15, 0.4)
        P0 = ql.scale * fraction
        for t in (tbase, 0.0, log(0.98 / 0.02), log(0.02 / 0.98))
            push!(seeds, (log(P0), t))
        end
    end
    for eta in (0.25, 0.4, 0.55)
        P0 = _pressure_eta(eta, ql)
        if isfinite(P0) && P0 > 0.0
            push!(seeds, (log(P0), tbase))
        end
    end

    for seed in unique(seeds)
        result = _bubble_newton(T, seed, p, ql, sl)
        if result !== nothing
            error = max(abs(result.f[1]), abs(result.f[2]))
            return (P_Pa=result.P, y_vapor=result.y,
                    rho_liquid_mol_m3=result.rhoL,
                    rho_vapor_mol_m3=result.rhoV,
                    fugacity_log_residual=error, converged=true,
                    message="binary fugacity equalities converged")
        end
    end
    return _bubble_failure("no distinct vapor-liquid solution converged")
end

end