module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Each row contains coefficients
# for the constant, (mbar-1)/mbar, and (mbar-1)(mbar-2)/mbar^2 terms.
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

# Small first-order forward differentiation implementation.
# It is used only internally; no differentiation package is required.
struct Jet{N} <: Number
    v::Float64
    d::NTuple{N,Float64}
end

_seed(v, i, ::Val{N}) where {N} =
    Jet{N}(Float64(v), ntuple(j -> j == i ? 1.0 : 0.0, N))

Base.zero(a::Jet{N}) where {N} = Jet{N}(0.0, ntuple(_ -> 0.0, N))
Base.one(a::Jet{N}) where {N} = Jet{N}(1.0, ntuple(_ -> 0.0, N))

Base.:+(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], N))
Base.:+(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v + Float64(b), a.d)
Base.:+(a::Real, b::Jet) = b + a

Base.:-(a::Jet{N}) where {N} =
    Jet{N}(-a.v, ntuple(i -> -a.d[i], N))
Base.:-(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.v - b.v, ntuple(i -> a.d[i] - b.d[i], N))
Base.:-(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v - Float64(b), a.d)
Base.:-(a::Real, b::Jet{N}) where {N} =
    Jet{N}(Float64(a) - b.v, ntuple(i -> -b.d[i], N))

Base.:*(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], N))
Base.:*(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v * Float64(b), ntuple(i -> a.d[i] * Float64(b), N))
Base.:*(a::Real, b::Jet) = b * a

function Base.:/(a::Jet{N}, b::Jet{N}) where {N}
    q = a.v / b.v
    return Jet{N}(q, ntuple(i -> (a.d[i] - q * b.d[i]) / b.v, N))
end
Base.:/(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v / Float64(b), ntuple(i -> a.d[i] / Float64(b), N))
function Base.:/(a::Real, b::Jet{N}) where {N}
    q = Float64(a) / b.v
    return Jet{N}(q, ntuple(i -> -q * b.d[i] / b.v, N))
end

function Base.:^(a::Jet{N}, n::Integer) where {N}
    n == 0 && return one(a)
    v = a.v^n
    f = n * a.v^(n - 1)
    return Jet{N}(v, ntuple(i -> f * a.d[i], N))
end

function Base.exp(a::Jet{N}) where {N}
    v = exp(a.v)
    return Jet{N}(v, ntuple(i -> v * a.d[i], N))
end
Base.log(a::Jet{N}) where {N} =
    Jet{N}(log(a.v), ntuple(i -> a.d[i] / a.v, N))
Base.log1p(a::Jet{N}) where {N} =
    Jet{N}(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), N))

function _positive_scalar(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    f = Float64(v)
    isfinite(f) && f > 0.0 ||
        throw(ArgumentError("$label must be finite and strictly positive"))
    return f
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    a = Float64[t for t in v]
    all(isfinite, a) || throw(ArgumentError("$label must contain finite numbers"))
    return a
end

function _inputs(T, x, m, sigma, epsilon, kij; mass=nothing)
    temperature = _positive_scalar(T, "T_K")
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (a, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(a) == n || throw(ArgumentError("$label has the wrong length"))
        all(t -> t > 0.0, a) ||
            throw(ArgumentError("$label entries must be strictly positive"))
    end

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has the wrong dimensions"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            t = kk[i, j] / 2.0 + kk[j, i] / 2.0
            kk[i, j] = t
            kk[j, i] = t
        end
    end

    masses = mass === nothing ? Float64[] : _vector(mass, "molar_mass_g_mol")
    if mass !== nothing
        length(masses) == n ||
            throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        all(t -> t > 0.0, masses) ||
            throw(ArgumentError("molar masses must be strictly positive"))
    end
    return (T=temperature, x=xx, m=mm, sigma=ss, epsilon=ee,
            kij=kk, mass=masses)
end

# Construct temperature/composition quantities once for each isotherm.
# T and x may also be Jets. This function deliberately does not normalize x:
# chemical-potential derivatives require unconstrained mole-fraction partials.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T)) for i in 1:n]
    mb = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        w = x[i] * m[i]
        mb = mb + w
        c1 = c1 + w * d[i]
        c2 = c2 + w * d[i]^2
        c3 = c3 + w * d[i]^3
    end

    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    ac = ntuple(j -> A_COEFF[j][1] + f1 * A_COEFF[j][2] +
                      f2 * A_COEFF[j][3], 7)
    bc = ntuple(j -> B_COEFF[j][1] + f1 * B_COEFF[j][2] +
                      f2 * B_COEFF[j][3], 7)

    mix1 = zero(mb / T)
    mix2 = zero(mb / T)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
        theta = eij / T
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        mix1 = mix1 + w * theta
        mix2 = mix2 + w * theta^2
    end

    number_per_eta = 6.0 / (pi * c3)
    molar_per_eta = number_per_eta / NUMBER_DENSITY_FACTOR
    return (
        T=T, x=x, m=m, d=d, mb=mb,
        moment12=c1 * c2 / (mb * c3),
        moment222=c2^3 / (mb * c3^2),
        zeta2_per_eta=c2 / c3,
        number_per_eta=number_per_eta,
        molar_per_eta=molar_per_eta,
        pressure_scale=R * T * molar_per_eta,
        ac=ac, bc=bc, mix1=mix1, mix2=mix2,
    )
end

_prepare(data) =
    _prepare(data.T, data.x, data.m, data.sigma, data.epsilon, data.kij)

function _polynomial(c, eta)
    p = c[7]
    dp = zero(p + eta)
    for j in 6:-1:1
        dp = dp * eta + p
        p = p * eta + c[j]
    end
    return p, dp
end

# Returns reduced residual Helmholtz energy and the FULL compressibility Z.
# The moment-ratio form eliminates divisions by zero at zero density.
function _kernel(c, eta)
    u = 1.0 - eta
    u2 = u^2
    u3 = u^3
    u4 = u^4
    z2 = eta * c.zeta2_per_eta

    ahs = 3.0 * c.moment12 * eta / u +
          c.moment222 * eta / u2 +
          (c.moment222 - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * c.moment12 * eta / u2 +
          c.moment222 * eta^2 * (3.0 - eta) / u3

    chain_a = zero(eta + c.mb)
    chain_z = zero(eta + c.mb)
    for i in eachindex(c.x)
        q = c.d[i] / 2.0
        gminus = eta / u + 3.0 * q * z2 / u2 +
                 2.0 * q^2 * z2^2 / u3
        rhodg = eta / u2 +
                q * (3.0 * z2 / u2 + 6.0 * z2 * eta / u3) +
                q^2 * (4.0 * z2^2 / u3 + 6.0 * z2^2 * eta / u4)
        weight = c.x[i] * (c.m[i] - 1.0)
        chain_a = chain_a + weight * log1p(gminus)
        chain_z = chain_z + weight * rhodg / (1.0 + gminus)
    end
    ahc = c.mb * ahs - chain_a
    zhc = c.mb * zhs - chain_z

    den2 = 2.0 - eta
    f = (8.0 * eta - 2.0 * eta^2) / u4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u2 * den2^2)
    c1 = 1.0 / (1.0 + c.mb * f + (1.0 - c.mb) * g)
    # C2 is dC1/deta; its leading minus sign is essential.
    c2 = -c1^2 * (
        c.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - c.mb) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u3 * den2^3)
    )
    i1, di1 = _polynomial(c.ac, eta)
    i2, di2 = _polynomial(c.bc, eta)
    rho_number = eta * c.number_per_eta

    adisp = -2.0 * pi * rho_number * i1 * c.mix1 -
             pi * rho_number * c.mb * c1 * i2 * c.mix2
    zdisp = -2.0 * pi * rho_number * (i1 + eta * di1) * c.mix1 -
             pi * rho_number * c.mb *
             (c1 * (i2 + eta * di2) + c2 * eta * i2) * c.mix2
    return ahc + adisp, 1.0 + zhc + zdisp
end

function _at_eta(c, eta)
    a, z = _kernel(c, eta)
    return (P=c.pressure_scale * eta * z, a=a, Z=z)
end

# Dimensionless derivative of pressure with respect to packing fraction.
function _slope(c, eta)
    e = _seed(eta, 1, Val(1))
    _, z = _kernel(c, e)
    return z.v + eta * z.d[1]
end

function _golden_minimum(f, lo, hi)
    ratio = 0.6180339887498949
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa = f(a)
    fb = f(b)
    for _ in 1:64
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
        hi - lo <= 1.0e-13 * max(abs(lo), abs(hi), 1.0e-12) && break
    end
    return fa < fb ? a : b
end

function _bisect_sign(f, lo, hi)
    flo = f(lo)
    for _ in 1:100
        mid = lo + (hi - lo) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return lo + (hi - lo) / 2.0
end

function _distinct_sorted(values)
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) ||
           abs(v - result[end]) >
           64.0 * eps(Float64) * max(abs(v), abs(result[end]), 1.0e-14)
            push!(result, v)
        end
    end
    return result
end

struct Isotherm{C}
    context::C
    bounds::Vector{Float64}
    pressures::Vector{Float64}
    stable::Vector{Int}
end

# Partition the isotherm at its stationary points. Logarithmic nodes resolve
# dilute states; linear nodes resolve dense states. Refining local extrema of
# the slope also detects narrow negative-slope pockets near criticality.
function _isotherm(c)
    isfinite(c.pressure_scale) && c.pressure_scale > 0.0 ||
        error("nonfinite isotherm scale")
    grid = vcat(
        [0.0],
        exp.(collect(range(log(1.0e-14), log(0.08); length=96))),
        collect(range(0.0, ETA_MAX; length=321)),
    )
    sort!(grid)
    unique!(grid)
    nodes = Tuple{Float64,Float64}[(e, _slope(c, e)) for e in grid]
    all(p -> isfinite(p[2]), nodes) || error("nonfinite pressure derivative")

    extra = Tuple{Float64,Float64}[]
    for i in 2:(length(nodes) - 1)
        sl = nodes[i - 1][2]
        sm = nodes[i][2]
        sr = nodes[i + 1][2]
        variation = abs(sm - sl) + abs(sr - sm)
        variation > 1.0e-10 * max(1.0, abs(sm)) || continue
        ismin = sm <= sl && sm <= sr && (sm < sl || sm < sr)
        ismax = sm >= sl && sm >= sr && (sm > sl || sm > sr)
        if ismin || ismax
            direction = ismin ? 1.0 : -1.0
            e = _golden_minimum(
                q -> direction * _slope(c, q),
                nodes[i - 1][1], nodes[i + 1][1],
            )
            s = _slope(c, e)
            isfinite(s) || error("nonfinite pressure derivative")
            push!(extra, (e, s))
        end
    end
    append!(nodes, extra)
    sort!(nodes; by=first)

    cuts = Float64[0.0, ETA_MAX]
    for i in 1:(length(nodes) - 1)
        a, sa = nodes[i]
        b, sb = nodes[i + 1]
        sa == 0.0 && push!(cuts, a)
        sb == 0.0 && push!(cuts, b)
        if a < b && sa != 0.0 && sb != 0.0 && signbit(sa) != signbit(sb)
            push!(cuts, _bisect_sign(e -> _slope(c, e), a, b))
        end
    end
    cuts = _distinct_sorted(cuts)
    pressures = [_at_eta(c, e).P for e in cuts]
    all(isfinite, pressures) || error("nonfinite isotherm pressure")
    stable = Int[]
    for i in 1:(length(cuts) - 1)
        mid = cuts[i] + (cuts[i + 1] - cuts[i]) / 2.0
        if _slope(c, mid) > 0.0 && pressures[i + 1] > pressures[i]
            push!(stable, i)
        end
    end
    return Isotherm(c, cuts, pressures, stable)
end

function _root_record(c, eta, target; loose=false)
    v = _at_eta(c, eta)
    tol = loose ? max(2.0e-6, 1.0e-8 * target) :
                  max(1.0e-7, 2.0e-10 * target)
    if !(eta > 0.0 && isfinite(v.P) && isfinite(v.a) &&
         isfinite(v.Z) && v.Z > 0.0 && abs(v.P - target) <= tol)
        return nothing
    end
    _slope(c, eta) >= -1.0e-8 || return nothing
    return (eta=eta, rho=eta * c.molar_per_eta, a=v.a, Z=v.Z,
            P=v.P, error=v.P - target)
end

function _interval_root(iso, interval, target)
    c = iso.context
    lo = iso.bounds[interval]
    hi = iso.bounds[interval + 1]
    pl = iso.pressures[interval]
    ph = iso.pressures[interval + 1]
    pl <= target <= ph || return nothing
    target == pl && return _root_record(c, lo, target; loose=true)
    target == ph && return _root_record(c, hi, target; loose=true)

    ideal_eta = target / c.pressure_scale
    fraction = clamp((target - pl) / (ph - pl), 0.05, 0.95)
    eta = lo < ideal_eta < hi ? ideal_eta : lo + fraction * (hi - lo)
    best_eta = eta
    best_error = Inf
    tolerance = max(1.0e-7, 2.0e-10 * target)

    for _ in 1:110
        value = _at_eta(c, eta)
        f = value.P - target
        if abs(f) < best_error
            best_error = abs(f)
            best_eta = eta
        end
        if abs(f) <= tolerance
            answer = _root_record(c, eta, target)
            answer !== nothing && return answer
        end
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        deriv = c.pressure_scale * _slope(c, eta)
        proposal = eta - f / deriv
        if !isfinite(proposal) || !(lo < proposal < hi)
            proposal = lo + (hi - lo) / 2.0
        end
        (proposal == eta || proposal == lo || proposal == hi) && break
        eta = proposal
    end
    return _root_record(c, best_eta, target; loose=true)
end

function _roots(iso, P)
    roots = NamedTuple[]
    for interval in iso.stable
        root = _interval_root(iso, interval, P)
        root === nothing && continue
        if isempty(roots) ||
           abs(root.eta - roots[end].eta) >
           128.0 * eps(Float64) * max(root.eta, roots[end].eta, 1.0e-14)
            push!(roots, root)
        end
    end
    return roots
end

function _select_root(roots, phase)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    index = argmin([r.a + r.Z - 1.0 - log(r.Z) for r in roots])
    return roots[index]
end

# Differentiate ares/(RT) at fixed molar density and unconstrained x.
# Molar and molecular reduced chemical potentials have the same numerical value.
function _thermo(data, rho, composition=data.x)
    n = length(composition)
    dimension = Val(n + 2)
    tj = _seed(data.T, 1, dimension)
    rj = _seed(rho, 2, dimension)
    xj = [_seed(composition[i], i + 2, dimension) for i in 1:n]
    cj = _prepare(tj, xj, data.m, data.sigma, data.epsilon, data.kij)
    aj, zj = _kernel(cj, rj / cj.molar_per_eta)
    a = aj.v
    z = zj.v
    z > 0.0 || error("fugacity is undefined for nonpositive Z")
    ax = [aj.d[i + 2] for i in 1:n]
    projection = sum(composition[i] * ax[i] for i in 1:n)
    mu = [a + z - 1.0 + ax[i] - projection for i in 1:n]
    lnphi = [q - log(z) for q in mu]
    h = R * data.T * (-data.T * aj.d[1] + z - 1.0)
    srho = R * (-a - data.T * aj.d[1])
    sp = srho + R * log(z)
    g = R * data.T * (a + z - 1.0 - log(z))
    all(isfinite, (a, z, h, srho, sp, g)) &&
        all(isfinite, lnphi) && all(isfinite, mu) ||
        error("nonfinite thermodynamic property")
    return (a=a, Z=z, A=R * data.T * a, H=h, Srho=srho, SP=sp,
            G=g, mu=mu, lnphi=lnphi,
            Z_from_helmholtz=1.0 + rho * aj.d[2])
end

function _state_failure(T, P, n, phase, status)
    return (
        T_K=T, P_Pa=P, rho_mol_m3=NaN, rho_mass_kg_m3=NaN,
        Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
        mu_res_over_RT=fill(NaN, n), lnphi=fill(NaN, n),
        pressure_residual_Pa=NaN, phase=String(phase),
        converged=false, status=status,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous pure-fluid or binary state. Phase is "stable",
"vapor", or "liquid". Sres_J_mol_K uses the equal-temperature,
equal-density ideal-gas reference of the supplied public table.
Sres_PT_J_mol_K uses the equal-temperature, equal-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    P = _positive_scalar(P_Pa, "P_Pa")
    data = _inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                   mass=molar_mass_g_mol)
    try
        iso = _isotherm(_prepare(data))
        root = _select_root(_roots(iso, P), phase)
        if root === nothing
            return _state_failure(data.T, P, length(data.x), phase,
                                  "no admissible pressure root was found")
        end
        if abs(root.error) / P > 1.0e-7
            return _state_failure(data.T, P, length(data.x), phase,
                                  "pressure root could not meet relative tolerance")
        end
        q = _thermo(data, root.rho)
        mass_density = root.rho * sum(data.x .* data.mass) / 1000.0
        return (
            T_K=data.T, P_Pa=P, rho_mol_m3=root.rho,
            rho_mass_kg_m3=mass_density,
            Z=q.Z, Ares_J_mol=q.A, Hres_J_mol=q.H,
            Sres_J_mol_K=q.Srho, Sres_PT_J_mol_K=q.SP,
            Gres_J_mol=q.G, mu_res_over_RT=q.mu, lnphi=q.lnphi,
            pressure_residual_Pa=root.error, phase=String(phase),
            converged=true, status="converged",
        )
    catch err
        err isa InterruptException && rethrow()
        return _state_failure(data.T, P, length(data.x), phase,
                              "numerical failure: " * sprint(showerror, err))
    end
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified molar density. Zero density
returns P=0, Z=1, and Ares=0. Negative computed pressure is an EOS result,
not an assertion of mechanical stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    data = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    c = _prepare(data)
    eta = rho / c.molar_per_eta
    isfinite(eta) && 0.0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the supported physical domain"))
    try
        a, z = _kernel(c, eta)
        P = rho * R * data.T * z
        if !all(isfinite, (a, z, P))
            return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
                    converged=false, status="nonfinite EOS result")
        end
        return (P_Pa=P, Z=z, Ares_J_mol=R * data.T * a,
                converged=true, status="evaluated")
    catch err
        err isa InterruptException && rethrow()
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
                converged=false,
                status="numerical failure: " * sprint(showerror, err))
    end
end

# Pure saturation is found by equality of Gibbs energy on the outer stable
# density branches. This also supplies binary starting estimates without
# critical-property databases or substance-specific correlations.
function _saturation_at(iso, u)
    P = exp(u)
    liquid = _interval_root(iso, last(iso.stable), P)
    vapor = _interval_root(iso, first(iso.stable), P)
    (liquid === nothing || vapor === nothing) && return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing
    delta = liquid.a + liquid.Z - log(liquid.Z) -
            vapor.a - vapor.Z + log(vapor.Z)
    isfinite(delta) || return nothing
    return (u=u, P=P, liquid=liquid, vapor=vapor, delta=delta)
end

function _saturation_valid(e)
    e === nothing && return false
    abs(e.delta) <= 2.0e-8 || return false
    log(e.liquid.rho / e.vapor.rho) > 1.0e-4 || return false
    max(abs(e.liquid.error), abs(e.vapor.error)) / e.P <= 1.0e-7 ||
        return false
    return true
end

function _saturation_bisect(iso, low, high)
    best = abs(low.delta) < abs(high.delta) ? low : high
    for iteration in 1:90
        u = (low.u + high.u) / 2.0
        current = _saturation_at(iso, u)
        current === nothing && return nothing
        abs(current.delta) < abs(best.delta) && (best = current)
        if abs(current.delta) <= 2.0e-10 && _saturation_valid(current)
            return merge(current, (iterations=iteration,))
        end
        if signbit(current.delta) == signbit(low.delta)
            low = current
        else
            high = current
        end
        high.u - low.u <= 2.0e-13 && break
    end
    return _saturation_valid(best) ? merge(best, (iterations=90,)) : nothing
end

function _pure_saturation(iso)
    length(iso.stable) >= 2 || return nothing
    v = first(iso.stable)
    l = last(iso.stable)
    lower = max(0.0, iso.pressures[v], iso.pressures[l])
    upper = min(iso.pressures[v + 1], iso.pressures[l + 1])
    upper > lower && upper > 0.0 || return nothing
    margin = (upper - lower) * 1.0e-9
    pmin = lower > 0.0 ? lower + margin : max(1.0e-10, upper * 1.0e-13)
    pmax = upper - margin
    0.0 < pmin < pmax || return nothing

    previous = nothing
    for u in range(log(pmin), log(pmax); length=60)
        current = _saturation_at(iso, u)
        current === nothing && continue
        if abs(current.delta) <= 2.0e-10 && _saturation_valid(current)
            return merge(current, (iterations=0,))
        end
        if previous !== nothing && signbit(previous.delta) != signbit(current.delta)
            answer = _saturation_bisect(iso, previous, current)
            answer !== nothing && return answer
        end
        previous = current
    end
    return nothing
end

# Both fractions are calculated explicitly, preserving a small second
# component even when the first rounds to 1.0 in floating-point arithmetic.
function _logistic_pair(v)
    if v >= 0.0
        t = exp(-v)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(v)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _bubble_at(data, isoL, isoV, y, u, v)
    isfinite(u) && isfinite(v) && -690.0 < u < 690.0 &&
        abs(v) < 700.0 || return nothing
    P = exp(u)
    lr = _roots(isoL, P)
    vr = _roots(isoV, P)
    (isempty(lr) || isempty(vr)) && return nothing
    liquid = last(lr)
    vapor = first(vr)
    log(liquid.rho / vapor.rho) > 1.0e-4 || return nothing
    ql = _thermo(data, liquid.rho, data.x)
    qv = _thermo(data, vapor.rho, y)
    f = (
        log(data.x[1]) + ql.lnphi[1] - log(y[1]) - qv.lnphi[1],
        log(data.x[2]) + ql.lnphi[2] - log(y[2]) - qv.lnphi[2],
    )
    all(isfinite, f) || return nothing
    return (u=u, v=v, P=P, y=y, liquid=liquid, vapor=vapor,
            F=f, norm=max(abs(f[1]), abs(f[2])), isoV=isoV)
end

function _bubble_trial(data, isoL, u, v)
    isfinite(u) && isfinite(v) && -690.0 < u < 690.0 &&
        abs(v) < 700.0 || return nothing
    y = _logistic_pair(v)
    c = _prepare(data.T, y, data.m, data.sigma, data.epsilon, data.kij)
    isoV = _isotherm(c)
    return _bubble_at(data, isoL, isoV, y, u, v)
end

function _bubble_valid(data, isoL, e)
    e === nothing && return false
    e.norm <= 2.0e-8 || return false
    log(e.liquid.rho / e.vapor.rho) > 1.0e-4 || return false
    max(abs(e.liquid.error), abs(e.vapor.error)) / e.P <= 1.0e-7 ||
        return false
    abs(sum(e.y) - 1.0) <= 1.0e-12 || return false
    if maximum(abs.(data.x .- e.y)) < 1.0e-6
        roots = _roots(isoL, e.P)
        length(roots) >= 2 || return false
        log(last(roots).rho / first(roots).rho) > 1.0e-4 || return false
    end
    return true
end

function _difference_column(base, plus, minus, h)
    if plus !== nothing && minus !== nothing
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

function _solve_bubble(data, isoL, u0, v0; initial=nothing)
    e = initial === nothing ? _bubble_trial(data, isoL, u0, v0) : initial
    e === nothing && return nothing
    for iteration in 1:50
        if e.norm <= 2.0e-8
            return _bubble_valid(data, isoL, e) ?
                   merge(e, (iterations=iteration,)) : nothing
        end
        h = 2.0e-4
        plus_p = _bubble_at(data, isoL, e.isoV, e.y, e.u + h, e.v)
        minus_p = _bubble_at(data, isoL, e.isoV, e.y, e.u - h, e.v)
        plus_y = _bubble_trial(data, isoL, e.u, e.v + h)
        minus_y = _bubble_trial(data, isoL, e.u, e.v - h)
        colp = _difference_column(e, plus_p, minus_p, h)
        coly = _difference_column(e, plus_y, minus_y, h)
        (colp === nothing || coly === nothing) && return nothing
        a, c = colp
        b, d = coly
        f1, f2 = e.F
        det = a * d - b * c
        scale = max(abs(a * d), abs(b * c), 1.0e-30)
        if abs(det) > 1.0e-12 * scale
            du = (-d * f1 + b * f2) / det
            dv = (c * f1 - a * f2) / det
        else
            # Regularized least squares when the Newton matrix is nearly singular.
            ridge = 1.0e-6 * (a^2 + b^2 + c^2 + d^2 + 1.0e-12)
            h11 = a^2 + c^2 + ridge
            h22 = b^2 + d^2 + ridge
            h12 = a * b + c * d
            g1 = a * f1 + c * f2
            g2 = b * f1 + d * f2
            detn = h11 * h22 - h12^2
            detn > 0.0 || return nothing
            du = (-h22 * g1 + h12 * g2) / detn
            dv = (h12 * g1 - h11 * g2) / detn
        end
        all(isfinite, (du, dv)) || return nothing
        limit = max(1.0, abs(du) / 2.0, abs(dv) / 4.0)
        du /= limit
        dv /= limit
        accepted = nothing
        step = 1.0
        for _ in 1:15
            trial = _bubble_trial(data, isoL, e.u + step * du, e.v + step * dv)
            if trial !== nothing &&
               (trial.norm < e.norm * (1.0 - 1.0e-4 * step) ||
                trial.norm <= 2.0e-8)
                accepted = trial
                break
            end
            step *= 0.5
        end
        accepted === nothing && return nothing
        e = accepted
    end
    return _bubble_valid(data, isoL, e) ? merge(e, (iterations=50,)) : nothing
end

function _bubble_failure(status)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        log_fugacity_residual=NaN, iterations=0,
        converged=false, status=status,
    )
end

function _bubble_output(e)
    return (
        P_Pa=e.P, y_vapor=copy(e.y),
        rho_liquid_mol_m3=e.liquid.rho,
        rho_vapor_mol_m3=e.vapor.rho,
        log_fugacity_residual=e.norm, iterations=e.iterations,
        converged=true, status="converged",
    )
end

function _bubble_impl(data)
    isoL = _isotherm(_prepare(data))
    if data.x[1] == 0.0 || data.x[2] == 0.0
        sat = _pure_saturation(isoL)
        sat === nothing &&
            return _bubble_failure("no resolved pure-component saturation state")
        return (
            P_Pa=sat.P, y_vapor=copy(data.x),
            rho_liquid_mol_m3=sat.liquid.rho,
            rho_vapor_mol_m3=sat.vapor.rho,
            log_fugacity_residual=abs(sat.delta), iterations=sat.iterations,
            converged=true, status="converged at pure-component endpoint",
        )
    end

    estimates = Float64[]
    for i in 1:2
        pure_context = _prepare(
            data.T, [1.0], [data.m[i]], [data.sigma[i]],
            [data.epsilon[i]], zeros(1, 1),
        )
        pure_iso = _isotherm(pure_context)
        sat = _pure_saturation(pure_iso)
        guess = sat === nothing ? 0.03 * pure_context.pressure_scale : sat.P
        isfinite(guess) && guess > 0.0 || return _bubble_failure("invalid initial scale")
        push!(estimates, guess)
    end
    p0 = sum(data.x .* estimates)
    v0 = log(data.x[1]) + log(estimates[1]) -
         log(data.x[2]) - log(estimates[2])
    v0 = clamp(v0, -690.0, 690.0)
    answer = _solve_bubble(data, isoL, log(p0), v0)
    answer !== nothing && return _bubble_output(answer)

    # Generic fallback grid. It uses only the supplied model parameters,
    # pure saturation estimates, and the liquid isotherm's stationary pressures.
    pressures = Float64[]
    for f in (0.01, 0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0)
        push!(pressures, p0 * f)
    end
    characteristic = 0.02 * isoL.context.pressure_scale
    for f in (0.001, 0.01, 0.1, 0.5, 1.0, 2.0)
        push!(pressures, characteristic * f)
    end
    append!(pressures, estimates)
    for i in 2:(length(isoL.pressures) - 1)
        p = isoL.pressures[i]
        if p > 0.0
            for f in (0.3, 0.8, 1.05)
                push!(pressures, p * f)
            end
        end
    end
    filter!(p -> isfinite(p) && p > 0.0, pressures)
    sort!(pressures)
    unique!(pressures)

    vx = log(data.x[1]) - log(data.x[2])
    logits = Float64[v0, vx, v0 - 2.0, v0 + 2.0, -6.0, -3.0,
                    -1.5, 0.0, 1.5, 3.0, 6.0]
    logits = clamp.(logits, -690.0, 690.0)
    unique!(logits)
    candidates = NamedTuple[]
    for v in logits
        y = _logistic_pair(v)
        context = _prepare(data.T, y, data.m, data.sigma, data.epsilon, data.kij)
        isoV = _isotherm(context)
        for p in pressures
            e = _bubble_at(data, isoL, isoV, y, log(p), v)
            e === nothing && continue
            if _bubble_valid(data, isoL, e)
                return _bubble_output(merge(e, (iterations=0,)))
            end
            push!(candidates, e)
        end
    end
    sort!(candidates; by=e -> e.norm)
    starts = NamedTuple[]
    for e in candidates
        if all(s -> abs(e.u - s.u) + abs(e.v - s.v) > 0.7, starts)
            push!(starts, e)
        end
        length(starts) >= 16 && break
    end
    for e in starts
        answer = _solve_bubble(data, isoL, e.u, e.v; initial=e)
        answer !== nothing && return _bubble_output(answer)
    end
    return _bubble_failure(
        "no distinct liquid-vapor equilibrium met the pressure and fugacity tolerances",
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point. Both component slots are
required; [1,0] and [0,1] use pure-component saturation. A failed search,
including unresolved coalescing phases, returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    data = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                   mass=molar_mass_g_mol)
    length(data.x) == 2 ||
        throw(ArgumentError("bubble_point requires two component slots"))
    try
        return _bubble_impl(data)
    catch err
        err isa InterruptException && rethrow()
        return _bubble_failure("numerical failure: " * sprint(showerror, err))
    end
end

end # module PCSAFT