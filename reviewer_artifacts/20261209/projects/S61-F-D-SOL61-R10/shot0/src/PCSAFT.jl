module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = Float64(pi / (3.0 * sqrt(2.0)))
const ETA_CEILING = ETA_MAX * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Tuple index 1 denotes power zero.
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

# Small, package-independent, first-order forward differentiation type.
struct _Dual
    v::Float64
    g::Vector{Float64}
end

_value(a::_Dual) = a.v
_value(a::Real) = Float64(a)

function _seed(v::Float64, index::Int, count::Int)
    g = zeros(Float64, count)
    g[index] = 1.0
    return _Dual(v, g)
end

Base.:+(a::_Dual, b::_Dual) = _Dual(a.v + b.v, a.g .+ b.g)
Base.:+(a::_Dual, b::Real) = _Dual(a.v + Float64(b), copy(a.g))
Base.:+(a::Real, b::_Dual) = b + a
Base.:-(a::_Dual) = _Dual(-a.v, .-a.g)
Base.:-(a::_Dual, b::_Dual) = _Dual(a.v - b.v, a.g .- b.g)
Base.:-(a::_Dual, b::Real) = _Dual(a.v - Float64(b), copy(a.g))
Base.:-(a::Real, b::_Dual) = _Dual(Float64(a) - b.v, .-b.g)

Base.:*(a::_Dual, b::_Dual) =
    _Dual(a.v * b.v, b.v .* a.g .+ a.v .* b.g)
Base.:*(a::_Dual, b::Real) =
    _Dual(a.v * Float64(b), a.g .* Float64(b))
Base.:*(a::Real, b::_Dual) = b * a

function Base.:/(a::_Dual, b::_Dual)
    v = a.v / b.v
    return _Dual(v, (a.g .- v .* b.g) ./ b.v)
end
Base.:/(a::_Dual, b::Real) =
    _Dual(a.v / Float64(b), a.g ./ Float64(b))
Base.:/(a::Real, b::_Dual) =
    _Dual(Float64(a) / b.v, (-Float64(a) / b.v^2) .* b.g)

function Base.:^(a::_Dual, n::Integer)
    if n == 0
        return _Dual(1.0, zeros(Float64, length(a.g)))
    end
    return _Dual(a.v^n, (n * a.v^(n - 1)) .* a.g)
end

function Base.exp(a::_Dual)
    v = exp(a.v)
    if v == 0.0
        return _Dual(0.0, zeros(Float64, length(a.g)))
    end
    return _Dual(v, v .* a.g)
end
Base.log(a::_Dual) = _Dual(log(a.v), a.g ./ a.v)
Base.log1p(a::_Dual) = _Dual(log1p(a.v), a.g ./ (1.0 + a.v))

struct _Fluid
    n::Int
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    kij::Matrix{Float64}
    sigma3_pair::Matrix{Float64}
    epsilon_pair::Matrix{Float64}
end

function _number(v, name)
    z = try
        Float64(v)
    catch
        throw(ArgumentError("$name must be a real scalar"))
    end
    isfinite(z) || throw(ArgumentError("$name must be finite"))
    return z
end

function _positive(v, name)
    z = _number(v, name)
    z > 0.0 || throw(ArgumentError("$name must be positive"))
    return z
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numbers"))
    end
    all(isfinite, a) || throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _composition(x, n)
    a = _vector(x, "composition")
    length(a) == n || throw(ArgumentError("composition dimension does not match components"))
    all(z -> z >= 0.0, a) || throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(a)
    (isfinite(s) && s > 0.0 && abs(s - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one (tolerance 1e-8)"))
    return a ./ s
end

function _model(m, sigma, epsilon, kij, mass=nothing)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("only one or two components are supported"))
    (length(sv) == n && length(ev) == n) ||
        throw(ArgumentError("component parameter dimensions must match"))
    all(z -> z > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))

    massv = mass === nothing ? ones(Float64, n) : _vector(mass, "molar_mass_g_mol")
    length(massv) == n || throw(ArgumentError("molar mass dimension must match"))
    all(z -> z > 0.0, massv) || throw(ArgumentError("molar masses must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    K = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 || throw(ArgumentError("kij diagonal must be zero"))
        K[i, i] = 0.0
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * K[i, j] + 0.5 * K[j, i]
            K[i, j] = v
            K[j, i] = v
        end
    end

    s3 = Matrix{Float64}(undef, n, n)
    ep = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        s3[i, j] = (0.5 * sv[i] + 0.5 * sv[j])^3
        ep[i, j] = sqrt(ev[i]) * sqrt(ev[j]) * (1.0 - K[i, j])
    end
    (all(isfinite, s3) && all(isfinite, ep)) ||
        throw(ArgumentError("pair parameters cannot be represented in Float64"))
    return _Fluid(n, mv, sv, ev, massv, K, s3, ep)
end

function _single_model(f::_Fluid, i::Int)
    return _model([f.m[i]], [f.sigma[i]], [f.epsilon[i]],
                  zeros(Float64, 1, 1), [f.mass[i]])
end

# The composition argument is deliberately NOT normalized here:
# chemical potentials require independent, unconstrained x derivatives.
function _isotherm(T, x, f::_Fluid)
    d = [f.sigma[i] * (1.0 - 0.12 * exp(-3.0 * f.epsilon[i] / T))
         for i in 1:f.n]
    mb = 0.0 * T
    for i in 1:f.n
        mb = mb + x[i] * f.m[i]
    end

    c = ntuple(4) do k
        v = 0.0 * T
        for i in 1:f.n
            v = v + x[i] * f.m[i] * d[i]^(k - 1)
        end
        (pi / 6.0) * v
    end

    w1 = (mb - 1.0) / mb
    w2 = (mb - 1.0) * (mb - 2.0) / mb^2
    a = ntuple(i -> A0[i] + w1 * A1[i] + w2 * A2[i], 7)
    b = ntuple(i -> B0[i] + w1 * B1[i] + w2 * B2[i], 7)

    s1 = 0.0 * T
    s2 = 0.0 * T
    for i in 1:f.n, j in 1:f.n
        e = f.epsilon_pair[i, j] / T
        w = x[i] * x[j] * f.m[i] * f.m[j] * f.sigma3_pair[i, j]
        s1 = s1 + w * e
        s2 = s2 + w * e^2
    end

    # These ratios remove apparent singularities at zero density.
    r12 = c[2] * c[3] / (c[1] * c[4])
    r3 = c[3]^3 / (c[1] * c[4]^2)
    return (d=d, c=c, mb=mb, a=a, b=b, s1=s1, s2=s2,
            r12=r12, r3=r3, factor=c[4] * NUMBER_DENSITY_FACTOR,
            x=x, m=f.m, n=f.n)
end

function _valid_isotherm(u)
    vals = (u.mb, u.factor, u.r12, u.r3, u.s1, u.s2,
            u.c..., u.a..., u.b..., u.d...)
    return all(v -> isfinite(_value(v)), vals) && _value(u.factor) > 0.0
end

function _polynomial(c, eta)
    v = c[7]
    dv = 0.0 * eta
    for k in 6:-1:1
        dv = dv * eta + v
        v = v * eta + c[k]
    end
    return v, dv
end

# rho is mol/m3; number density is molecules/angstrom^3.
# Both scalar and differentiated evaluations use this same core.
function _eos(rho, u)
    rn = rho * NUMBER_DENSITY_FACTOR
    eta = rho * u.factor
    q = 1.0 - eta
    z2 = rn * u.c[3]

    ahs = 3.0 * u.r12 * eta / q +
          u.r3 * eta / q^2 +
          (u.r3 - 1.0) * log1p(-eta)

    zhs = eta / q +
          3.0 * u.r12 * eta / q^2 +
          u.r3 * eta^2 * (3.0 - eta) / q^3

    ahc = u.mb * ahs
    zhc = u.mb * zhs
    for i in 1:u.n
        t = 0.5 * u.d[i]
        g = 1.0 / q + 3.0 * t * z2 / q^2 +
            2.0 * t^2 * z2^2 / q^3
        rho_g_rho = eta / q^2 +
            t * (3.0 * z2 / q^2 + 6.0 * z2 * eta / q^3) +
            t^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * eta / q^4)
        chain = u.x[i] * (u.m[i] - 1.0)
        ahc = ahc - chain * log(g)
        zhc = zhc - chain * rho_g_rho / g
    end

    fa = (8.0 * eta - 2.0 * eta^2) / q^4
    fb = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (q * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + u.mb * fa + (1.0 - u.mb) * fb)
    c2 = -c1^2 * (
         u.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
         (1.0 - u.mb) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (q * (2.0 - eta))^3)

    i1, i1_eta = _polynomial(u.a, eta)
    i2, i2_eta = _polynomial(u.b, eta)

    adisp = -2.0 * pi * rn * i1 * u.s1 -
             pi * rn * u.mb * c1 * i2 * u.s2
    zdisp = -2.0 * pi * rn * (i1 + eta * i1_eta) * u.s1 -
             pi * rn * u.mb *
             (c1 * (i2 + eta * i2_eta) + c2 * eta * i2) * u.s2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta,
            ahc=ahc, adisp=adisp)
end

function _failed_pressure(message)
    return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false, message=message)
end

function _failed_state(n, message)
    return (P_Pa=NaN, rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), mu_res_over_RT=fill(NaN, n),
            Z_from_helmholtz=NaN, dP_drho=NaN,
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a fixed molar density. Zero density is
supported. Finite negative pressures are valid EOS evaluations and do not
imply mechanical stability. Densities beyond close packing are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _number(rho_mol_m3, "rho_mol_m3")
    rho >= 0.0 || throw(ArgumentError("rho_mol_m3 must be nonnegative"))
    f = _model(m, sigma_A, epsilon_K, kij)
    xf = _composition(x, f.n)
    u = _isotherm(T, xf, f)
    _valid_isotherm(u) || return _failed_pressure("Nonfinite isotherm calculation")
    eta = rho * u.factor
    isfinite(eta) || return _failed_pressure("Nonfinite packing fraction")
    eta <= ETA_MAX || throw(DomainError(eta, "density exceeds close packing"))
    e = _eos(rho, u)
    P = rho * R * T * e.Z
    A = R * T * e.a
    all(isfinite, (P, e.Z, A)) ||
        return _failed_pressure("Nonfinite pressure or Helmholtz energy")
    return (P_Pa=P, Z=e.Z, Ares_J_mol=A, converged=true, message="")
end

# Density derivatives are obtained from the analytic pressure expression.
function _eta_eval(eta::Float64, T::Float64, u)
    ed = _Dual(eta, [1.0])
    e = _eos(ed / u.factor, u)
    z = e.Z.v
    slope = z + eta * e.Z.g[1]
    P = R * T * (eta / u.factor) * z
    return (Z=z, slope=slope, P=P)
end

function _bisect(fun, left, right)
    fl = fun(left)
    fr = fun(right)
    (isfinite(fl) && isfinite(fr)) || return NaN
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) == signbit(fr) && return NaN
    for iteration in 1:110
        mid = left + 0.5 * (right - left)
        fm = fun(mid)
        isfinite(fm) || return NaN
        if fm == 0.0 || right - left <= 1.0e-12 * max(abs(mid), 1.0e-12)
            return mid
        end
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
            fr = fm
        end
    end
    return left + 0.5 * (right - left)
end

function _golden_min(fun, left, right)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = right - ratio * (right - left)
    b = left + ratio * (right - left)
    fa = fun(a)
    fb = fun(b)
    for iteration in 1:48
        (isfinite(fa) && isfinite(fb)) || return NaN
        if fa < fb
            right = b
            b = a
            fb = fa
            a = right - ratio * (right - left)
            fa = fun(a)
        else
            left = a
            a = b
            fa = fb
            b = left + ratio * (right - left)
            fb = fun(b)
        end
    end
    return fa < fb ? a : b
end

function _deduplicate(values; rtol=1.0e-8)
    sorted = sort(filter(isfinite, values))
    result = Float64[]
    for v in sorted
        if isempty(result) ||
           abs(v - result[end]) > rtol * max(abs(v), abs(result[end]), 1.0e-18)
            push!(result, v)
        end
    end
    return result
end

# Partition pressure into monotonic intervals. Local slope minima receive
# additional refinement to reveal narrow pairs of spinodals near criticality.
function _spinodals(T::Float64, u)
    grid = vcat(0.0,
                exp.(range(log(1.0e-18), log(0.02), length=96)),
                collect(range(0.02, ETA_CEILING, length=513))[2:end])
    slope(t) = _eta_eval(Float64(t), T, u).slope
    values = [slope(t) for t in grid]
    all(isfinite, values) || return nothing

    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if values[i] < values[i - 1] && values[i] < values[i + 1] &&
           values[i] < 0.5
            t = _golden_min(slope, grid[i - 1], grid[i + 1])
            isfinite(t) && push!(extra, t)
        end
    end

    nodes = _deduplicate(vcat(grid, extra); rtol=1.0e-13)
    vals = [slope(t) for t in nodes]
    all(isfinite, vals) || return nothing
    roots = Float64[]
    for i in 1:(length(nodes) - 1)
        if vals[i] == 0.0
            push!(roots, nodes[i])
        end
        if vals[i] != 0.0 && vals[i + 1] != 0.0 &&
           signbit(vals[i]) != signbit(vals[i + 1])
            t = _bisect(slope, nodes[i], nodes[i + 1])
            isfinite(t) && push!(roots, t)
        end
    end
    vals[end] == 0.0 && push!(roots, nodes[end])
    return _deduplicate(roots)
end

# Safeguarded Newton iteration on eta*Z - eta_ideal.
function _pressure_root(T, P, u, left, right)
    ideal = (P / (R * T)) * u.factor
    (isfinite(ideal) && ideal > 0.0) || return NaN

    residual(t) = t * _eta_eval(Float64(t), T, u).Z - ideal
    fl = residual(left)
    fr = residual(right)
    (isfinite(fl) && isfinite(fr)) || return NaN
    abs(fl) <= 2.0e-11 * ideal && return left
    abs(fr) <= 2.0e-11 * ideal && return right
    signbit(fl) == signbit(fr) && return NaN

    eta = left == 0.0 && left < ideal < right ?
          ideal : left + 0.5 * (right - left)
    for iteration in 1:110
        info = _eta_eval(Float64(eta), T, u)
        fv = eta * info.Z - ideal
        (isfinite(fv) && isfinite(info.slope)) || return NaN
        abs(fv) <= 2.0e-11 * ideal && return eta

        if signbit(fv) == signbit(fl)
            left = eta
            fl = fv
        else
            right = eta
            fr = fv
        end

        candidate = info.slope == 0.0 ? NaN : eta - fv / info.slope
        if !isfinite(candidate) || !(left < candidate < right) || candidate == eta
            candidate = left + 0.5 * (right - left)
        end
        if candidate == left || candidate == right
            break
        end
        eta = candidate
    end

    er = residual(eta)
    return isfinite(er) && abs(er) <= 1.0e-8 * ideal ? eta : NaN
end

function _density_roots(T::Float64, P::Float64, u, spins)
    spins === nothing && return Float64[]
    ideal = (P / (R * T)) * u.factor
    (isfinite(ideal) && ideal > 0.0) || return Float64[]
    bounds = vcat(0.0, spins, ETA_CEILING)
    densities = Float64[]
    for i in 1:(length(bounds) - 1)
        eta = _pressure_root(T, P, u, bounds[i], bounds[i + 1])
        if isfinite(eta) && eta > 0.0
            info = _eta_eval(eta, T, u)
            error = abs(eta * info.Z - ideal) / ideal
            rho = eta / u.factor
            if isfinite(rho) && rho > 0.0 && info.Z > 0.0 &&
               info.slope >= -1.0e-8 && error <= 1.0e-8
                push!(densities, rho)
            end
        end
    end
    return _deduplicate(densities; rtol=1.0e-7)
end

# This calculation remains defined at negative EOS pressures so that bubble
# iterations may traverse intermediate states without taking log(Z).
function _raw_properties(T::Float64, rho::Float64, x, f::_Fluid)
    nv = f.n + 2
    td = _seed(T, 1, nv)
    rd = _seed(rho, 2, nv)
    xd = [_seed(x[i], i + 2, nv) for i in 1:f.n]
    u = _isotherm(td, xd, f)
    _valid_isotherm(u) || return nothing
    e = _eos(rd, u)
    a = e.a.v
    Z = e.Z.v
    ax = e.a.g[3:end]
    weighted = dot(x, ax)
    mu = [a + (Z - 1.0) + ax[i] - weighted for i in 1:f.n]
    P = rho * R * T * Z
    dP = R * T * (Z + rho * e.Z.g[2])
    zh = 1.0 + rho * e.a.g[2]
    vals = (a, Z, e.eta.v, P, dP, zh, e.a.g..., e.Z.g..., mu...)
    all(isfinite, vals) || return nothing
    0.0 <= e.eta.v <= ETA_MAX || return nothing
    return (a=a, Z=Z, eta=e.eta.v, da_dT=e.a.g[1],
            da_drho=e.a.g[2], gradient_x=ax, mu=mu,
            P=P, dP_drho=dP, Z_from_helmholtz=zh)
end

function _properties(T::Float64, rho::Float64, x, f::_Fluid)
    p = _raw_properties(T, rho, x, f)
    if p === nothing || p.Z <= 0.0
        return _failed_state(f.n, "Nonfinite state properties or nonpositive Z")
    end
    rt = R * T
    lnz = log(p.Z)
    A = rt * p.a
    H = -R * T^2 * p.da_dT + rt * (p.Z - 1.0)
    # Public reference entropy is relative to ideal gas at the same T and rho.
    S = -R * (p.a + T * p.da_dT)
    Spt = S + R * lnz
    G = rt * (p.a + p.Z - 1.0 - lnz)
    massrho = rho * dot(x, f.mass) / 1000.0
    lnphi = p.mu .- lnz
    all(isfinite, (A, H, S, Spt, G, massrho, lnphi...)) ||
        return _failed_state(f.n, "Nonfinite caloric or fugacity properties")
    return (P_Pa=p.P, rho_mol_m3=rho, rho_mass_kg_m3=massrho, Z=p.Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_PT_J_mol_K=Spt, Gres_J_mol=G,
            lnphi=lnphi, mu_res_over_RT=p.mu,
            Z_from_helmholtz=p.Z_from_helmholtz, dP_drho=p.dP_drho,
            converged=true, message="")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find homogeneous mechanically admissible density roots. `phase` is "vapor",
"liquid", or "stable". Stable selects minimum molar Gibbs energy among roots
at this composition; it does not perform a global mixture flash.
Sres_J_mol_K uses the ideal-gas reference at the same T and density.
Sres_PT_J_mol_K provides the reference at the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    f = _model(m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    xf = _composition(x, f.n)
    u = _isotherm(T, xf, f)
    _valid_isotherm(u) ||
        return _failed_state(f.n, "Nonfinite isotherm calculation")
    spins = _spinodals(T, u)
    roots = _density_roots(T, P, u, spins)
    isempty(roots) &&
        return _failed_state(f.n, "No admissible homogeneous density root converged")

    if phase == "vapor"
        return _properties(T, first(roots), xf, f)
    elseif phase == "liquid"
        return _properties(T, last(roots), xf, f)
    end
    states = [_properties(T, rho, xf, f) for rho in roots]
    valid = filter(s -> s.converged, states)
    isempty(valid) && return _failed_state(f.n, "No finite state properties")
    return valid[argmin([s.Gres_J_mol for s in valid])]
end

function _failed_bubble(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, iterations=0, message=message)
end

# Pure-fluid saturation: bracket equality of liquid/vapor Gibbs energies.
function _saturation_delta(T, P, u, spins)
    roots = _density_roots(T, P, u, spins)
    length(roots) >= 2 || return nothing
    rv = first(roots)
    rl = last(roots)
    log(rl) - log(rv) > log1p(1.0e-5) || return nothing
    el = _eos(rl, u)
    ev = _eos(rv, u)
    (el.Z > 0.0 && ev.Z > 0.0) || return nothing
    delta = (el.a + el.Z - 1.0 - log(el.Z)) -
            (ev.a + ev.Z - 1.0 - log(ev.Z))
    isfinite(delta) || return nothing
    return (delta=delta, rl=rl, rv=rv)
end

function _saturation(T::Float64, f::_Fluid)
    u = _isotherm(T, [1.0], f)
    _valid_isotherm(u) || return nothing
    spins = _spinodals(T, u)
    (spins !== nothing && length(spins) >= 2) || return nothing
    spin_pressures = [_eta_eval(t, T, u).P for t in spins]
    positive = filter(p -> isfinite(p) && p > 0.0, spin_pressures)
    isempty(positive) && return nothing
    pmax = maximum(positive)
    isfinite(pmax) && pmax > 0.0 || return nothing

    pressures = collect(exp.(range(log(pmax) + log(1.0e-12),
                                   log(pmax) + log1p(-1.0e-7), length=96)))
    for p in positive, factor in (1.0 - 1.0e-6, 1.0 + 1.0e-6)
        q = p * factor
        0.0 < q < pmax && push!(pressures, q)
    end
    pressures = _deduplicate(pressures; rtol=1.0e-12)
    previous = nothing
    previous_P = NaN

    for P in pressures
        current = _saturation_delta(T, P, u, spins)
        current === nothing && continue
        if abs(current.delta) <= 1.0e-9
            return (P=P, rl=current.rl, rv=current.rv)
        end
        if previous !== nothing &&
           signbit(previous.delta) != signbit(current.delta)
            lo = log(previous_P)
            hi = log(P)
            flo = previous.delta
            for iteration in 1:75
                mid = lo + 0.5 * (hi - lo)
                pmid = exp(mid)
                trial = _saturation_delta(T, pmid, u, spins)
                trial === nothing && break
                if abs(trial.delta) <= 1.0e-9
                    return (P=pmid, rl=trial.rl, rv=trial.rv)
                end
                if signbit(trial.delta) == signbit(flo)
                    lo = mid
                    flo = trial.delta
                else
                    hi = mid
                end
                if hi - lo < 1.0e-11
                    if abs(trial.delta) <= 1.0e-6
                        return (P=pmid, rl=trial.rl, rv=trial.rv)
                    end
                    break
                end
            end
        end
        previous = current
        previous_P = P
    end
    return nothing
end

# Compute both fractions explicitly, retaining very small positive fractions.
function _vapor_composition(w::Float64)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _scaled_asinh(p, scale)
    z = p / scale
    if isfinite(z)
        return asinh(z)
    end
    return sign(p) * (log(abs(p)) - log(scale) + log(2.0))
end

# Unknowns are log eta_liquid, log eta_vapor, and vapor log odds.
# Chemical-potential equality uses log(rho*x) + mu_res/(RT), which avoids
# taking log(Z) at negative-pressure intermediate iterates.
function _bubble_trial(v, T, x, f, ul, pref)
    all(isfinite, v) || return nothing
    (-700.0 < v[1] < log(ETA_CEILING) &&
     -700.0 < v[2] < log(ETA_CEILING) &&
     abs(v[3]) < 700.0) || return nothing

    y = _vapor_composition(v[3])
    all(t -> t > 0.0 && isfinite(t), y) || return nothing
    uv = _isotherm(T, y, f)
    _valid_isotherm(uv) || return nothing
    rl = exp(v[1]) / ul.factor
    rv = exp(v[2]) / uv.factor
    (isfinite(rl) && isfinite(rv) && rl > 0.0 && rv > 0.0) || return nothing
    log(rl) - log(rv) > log1p(1.0e-6) || return nothing

    pl = _raw_properties(T, rl, x, f)
    pv = _raw_properties(T, rv, y, f)
    (pl !== nothing && pv !== nothing) || return nothing
    r = [_scaled_asinh(pl.P, pref) - _scaled_asinh(pv.P, pref),
         log(rl) + log(x[1]) + pl.mu[1] -
         log(rv) - log(y[1]) - pv.mu[1],
         log(rl) + log(x[2]) + pl.mu[2] -
         log(rv) - log(y[2]) - pv.mu[2]]
    all(isfinite, r) || return nothing
    return (residual=r, PL=pl.P, PV=pv.P, rl=rl, rv=rv,
            y=y, liquid=pl, vapor=pv)
end

function _accept_bubble(trial, T, x, f, ul, spinl, iterations)
    maximum(abs.(trial.residual)) <= 2.0e-8 || return nothing
    (trial.PL > 0.0 && trial.PV > 0.0) || return nothing
    abs(trial.PL - trial.PV) <= 5.0e-7 * max(trial.PL, trial.PV) || return nothing
    (trial.liquid.dP_drho > 0.0 && trial.vapor.dP_drho > 0.0) || return nothing
    log(trial.rl) - log(trial.rv) > log1p(1.0e-5) || return nothing

    P = 0.5 * trial.PL + 0.5 * trial.PV
    uv = _isotherm(T, trial.y, f)
    spinv = _spinodals(T, uv)
    rootsl = _density_roots(T, P, ul, spinl)
    rootsv = _density_roots(T, P, uv, spinv)
    (isempty(rootsl) || isempty(rootsv)) && return nothing
    rl = last(rootsl)
    rv = first(rootsv)
    (abs(rl / trial.rl - 1.0) <= 2.0e-5 &&
     abs(rv / trial.rv - 1.0) <= 2.0e-5) || return nothing
    log(rl) - log(rv) > log1p(1.0e-5) || return nothing

    liquid = _properties(T, rl, x, f)
    vapor = _properties(T, rv, trial.y, f)
    (liquid.converged && vapor.converged &&
     liquid.dP_drho > 0.0 && vapor.dP_drho > 0.0) || return nothing
    balance = log.(x) .+ liquid.lnphi .- log.(trial.y) .- vapor.lnphi
    maximum(abs.(balance)) <= 5.0e-7 || return nothing

    y = trial.y ./ sum(trial.y)
    return (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=rl,
            rho_vapor_mol_m3=rv, converged=true, iterations=iterations,
            message="")
end

function _bubble_newton(start, T, x, f, ul, spinl)
    v = copy(start)
    y0 = _vapor_composition(v[3])
    uv0 = _isotherm(T, y0, f)
    _valid_isotherm(uv0) || return nothing
    pref = R * T * exp(v[2]) / uv0.factor
    isfinite(pref) && pref > 0.0 || return nothing
    trial = _bubble_trial(v, T, x, f, ul, pref)
    trial === nothing && return nothing

    for iteration in 1:80
        r = trial.residual
        if maximum(abs.(r)) <= 2.0e-8
            accepted = _accept_bubble(trial, T, x, f, ul, spinl, iteration)
            accepted !== nothing && return accepted
        end

        J = zeros(Float64, 3, 3)
        h = 1.0e-4
        for j in 1:3
            vp = copy(v)
            vm = copy(v)
            vp[j] += h
            vm[j] -= h
            plus = _bubble_trial(vp, T, x, f, ul, pref)
            minus = _bubble_trial(vm, T, x, f, ul, pref)
            if plus !== nothing && minus !== nothing
                J[:, j] = (plus.residual .- minus.residual) ./ (2.0 * h)
            elseif plus !== nothing
                J[:, j] = (plus.residual .- r) ./ h
            elseif minus !== nothing
                J[:, j] = (r .- minus.residual) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing

        improved = false
        oldnorm = norm(r)
        for regularization in (0.0, 1.0e-8, 1.0e-5, 1.0e-2)
            step = try
                if regularization == 0.0
                    -(J \ r)
                else
                    -(transpose(J) * J +
                      regularization * Matrix{Float64}(I, 3, 3)) \
                      (transpose(J) * r)
                end
            catch
                nothing
            end
            step === nothing && continue
            all(isfinite, step) || continue
            largest = maximum(abs.(step))
            largest > 4.0 && (step = step .* (4.0 / largest))

            damping = 1.0
            for search in 1:24
                nextv = v .+ damping .* step
                nexttrial = _bubble_trial(nextv, T, x, f, ul, pref)
                if nexttrial !== nothing &&
                   norm(nexttrial.residual) < oldnorm * (1.0 - 1.0e-4 * damping)
                    v = nextv
                    trial = nexttrial
                    improved = true
                    break
                end
                damping *= 0.5
            end
            improved && break
        end
        improved || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point. Pure-component endpoints, and
one-component inputs as a convenience, use pure-fluid saturation.
A failed or unresolved calculation returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    f = _model(m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    x = _composition(x_liquid, f.n)
    active = findall(t -> t > 0.0, x)
    if length(active) == 1
        i = first(active)
        saturation = _saturation(T, _single_model(f, i))
        saturation === nothing &&
            return _failed_bubble(f.n, "No distinct pure-fluid saturation state converged")
        return (P_Pa=saturation.P, y_vapor=copy(x),
                rho_liquid_mol_m3=saturation.rl,
                rho_vapor_mol_m3=saturation.rv,
                converged=true, iterations=0, message="")
    end

    ul = _isotherm(T, x, f)
    _valid_isotherm(ul) ||
        return _failed_bubble(f.n, "Nonfinite liquid isotherm")
    spinl = _spinodals(T, ul)
    spinl === nothing &&
        return _failed_bubble(f.n, "Liquid density search was nonfinite")

    # Parameter-derived starting estimates only; no compound database is used.
    component_pressures = Float64[]
    for i in 1:2
        fi = _single_model(f, i)
        sat = _saturation(T, fi)
        if sat === nothing
            ui = _isotherm(T, [1.0], fi)
            _valid_isotherm(ui) ||
                return _failed_bubble(f.n, "Nonfinite component starting estimate")
            push!(component_pressures, R * T * 0.025 / ui.factor)
        else
            push!(component_pressures, sat.P)
        end
    end
    all(p -> isfinite(p) && p > 0.0, component_pressures) ||
        return _failed_bubble(f.n, "No finite bubble starting estimate")

    logs = log.(x) .+ log.(component_pressures)
    peak = maximum(logs)
    logp = peak + log(sum(exp.(logs .- peak)))
    Pguess = exp(logp)
    isfinite(Pguess) && Pguess > 0.0 ||
        return _failed_bubble(f.n, "Bubble starting pressure is not representable")
    wguess = clamp(logs[1] - logs[2], -690.0, 690.0)
    yguess = _vapor_composition(wguess)
    uvguess = _isotherm(T, yguess, f)
    _valid_isotherm(uvguess) ||
        return _failed_bubble(f.n, "Nonfinite vapor starting estimate")

    initial_roots = _density_roots(T, Pguess, ul, spinl)
    el = isempty(initial_roots) ? 0.4 : last(initial_roots) * ul.factor
    el = clamp(el, 0.05, 0.68)
    ev = clamp((Pguess / (R * T)) * uvguess.factor, 1.0e-10, 0.10)
    starts = Vector{Float64}[]
    push!(starts, [log(el), log(ev), wguess])

    for pressure_factor in (0.25, 4.0)
        roots = _density_roots(T, Pguess * pressure_factor, ul, spinl)
        etal = isempty(roots) ? el : last(roots) * ul.factor
        etal = clamp(etal, 0.05, 0.68)
        etav = clamp(ev * pressure_factor, 1.0e-12, 0.12)
        push!(starts, [log(etal), log(etav), wguess])
    end

    vapor_seeds = (clamp(ev * 0.1, 1.0e-12, 0.03), ev, 0.04)
    for etal in (0.25, 0.4, 0.55), etav in vapor_seeds, shift in (0.0, -2.0, 2.0)
        push!(starts, [log(etal), log(etav), clamp(wguess + shift, -690.0, 690.0)])
    end
    push!(starts, [log(0.18), log(0.10), wguess])
    push!(starts, [log(0.4), log(ev), log(x[1]) - log(x[2])])

    for start in starts
        result = _bubble_newton(start, T, x, f, ul, spinl)
        result !== nothing && return result
    end
    return _failed_bubble(f.n,
        "No distinct, mechanically stable bubble point passed pressure and fugacity checks")
end

end