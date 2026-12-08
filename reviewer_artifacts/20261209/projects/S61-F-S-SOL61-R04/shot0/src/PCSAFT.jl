module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const MOL_TO_A3 = N_A * 1.0e-30
const MAX_ETA = pi / (3.0 * sqrt(2.0)) - 1.0e-10

# Gross and Sadowski (2001), Table 1. Entries correspond to powers 0:6.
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

# A second-order scalar jet. The fields contain the value and actual
# first and second derivatives, rather than Taylor coefficients.
# Differentiating the common Helmholtz expression avoids maintaining
# separate, potentially inconsistent pressure and caloric equations.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d, a.dd)
Base.:-(a::Real, b::Jet) = (-b) + a

Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, a.d * b.v + a.v * b.d,
        a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    z = 1.0 / a.v
    Jet(z, -a.d * z^2, 2.0 * a.d^2 * z^3 - a.dd * z^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * (1.0 / b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0, 0.0, 0.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    Jet(a.v^n, n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd +
        n * (n - 1) * a.v^(n - 2) * a.d^2)
end

function Base.exp(a::Jet)
    z = exp(a.v)
    Jet(z, z * a.d, z * (a.dd + a.d^2))
end

Base.log(a::Jet) =
    Jet(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)

function Base.log1p(a::Jet)
    z = 1.0 + a.v
    Jet(log1p(a.v), a.d / z, a.dd / z - (a.d / z)^2)
end

_value(a::Jet) = a.v
_value(a::Real) = Float64(a)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    epsilon_pair::Matrix{Float64}
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) ||
        throw(ArgumentError("$name must contain finite real numbers"))
    a
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    z
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("exactly one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(z -> z > 0.0, mm) &&
    all(z -> z > 0.0, ss) &&
    all(z -> z > 0.0, ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n-by-n matrix"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            z = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = z
            kk[j, i] = z
        end
    end
    s3 = zeros(n, n)
    ep = zeros(n, n)
    for i in 1:n, j in 1:n
        s3[i, j] = (0.5 * (ss[i] + ss[j]))^3
        ep[i, j] = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
    end
    all(isfinite, s3) && all(isfinite, ep) ||
        throw(ArgumentError("component parameters overflow the working precision"))
    Model(mm, ss, ee, kk, s3, ep)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n ||
        throw(ArgumentError("composition length must equal component count"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(xx)
    isfinite(s) && s > 0.0 && abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./ s
end

function _masses(mass, n)
    a = _vector(mass, "molar_mass_g_mol")
    length(a) == n ||
        throw(ArgumentError("molar mass length must equal component count"))
    all(z -> z > 0.0, a) ||
        throw(ArgumentError("molar masses must be positive"))
    a
end

function _submodel(model, i)
    _model([model.m[i]], [model.sigma[i]], [model.epsilon[i]],
           zeros(1, 1))
end

# Reduced residual Helmholtz energy a = Ares/(n R T).
# rho is externally a molar density in mol/m^3.
# Composition derivatives deliberately do not renormalize x.
function _helmholtz(T, rho, x, model::Model)
    n = length(model.m)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        s0 = s0 + w
        s1 = s1 + w * d[i]
        s2 = s2 + w * d[i]^2
        s3 = s3 + w * d[i]^3
    end
    rn = rho * MOL_TO_A3
    zeta2 = (pi / 6.0) * rn * s2
    eta = (pi / 6.0) * rn * s3
    om = 1.0 - eta
    mbar = s0

    # Algebraic form of A.6 using density-independent moment ratios.
    # Unlike the direct zeta formula, this also has a regular rho=0 limit.
    r1 = s1 * s2 / (s0 * s3)
    r2 = s2^3 / (s0 * s3^2)
    ahs = 3.0 * r1 * eta / om +
          r2 * eta / om^2 +
          (r2 - 1.0) * log1p(-eta)
    ahc = mbar * ahs
    for i in 1:n
        h = 0.5 * d[i]
        # g_ii - 1 is evaluated directly for dilute-limit accuracy.
        gm1 = eta / om + 3.0 * h * zeta2 / om^2 +
              2.0 * h^2 * zeta2^2 / om^3
        ahc = ahc - x[i] * (model.m[i] - 1.0) * log1p(gm1)
    end

    f = (mbar - 1.0) / mbar
    g = f * (mbar - 2.0) / mbar
    i1 = 0.0
    i2 = 0.0
    for j in 7:-1:1
        i1 = i1 * eta + A0[j] + f * A1[j] + g * A2[j]
        i2 = i2 * eta + B0[j] + f * B1[j] + g * B2[j]
    end
    c1 = 1.0 /
         (1.0 + mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
          (1.0 - mbar) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          (om * (2.0 - eta))^2)

    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        e = model.epsilon_pair[i, j] / T
        e1 = e1 + w * e
        e2 = e2 + w * e^2
    end
    adisp = -2.0 * pi * rn * i1 * e1 -
            pi * rn * mbar * c1 * i2 * e2
    ahc + adisp
end

# rho = scale * eta at fixed T and composition.
function _density_scale(T, x, model)
    s3 = 0.0
    for i in eachindex(x)
        d = model.sigma[i] *
            (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        s3 += x[i] * model.m[i] * d^3
    end
    scale = 6.0 / (pi * MOL_TO_A3 * s3)
    isfinite(scale) && scale > 0.0 ||
        throw(ArgumentError("parameters do not give a finite density scale"))
    scale
end

function _point(T, x, model, scale, eta::Float64)
    a = _helmholtz(T, Jet(eta, 1.0, 0.0) * scale, x, model)
    z = 1.0 + eta * a.d
    p = R * T * scale * eta * z
    dp = R * T * scale * (1.0 + 2.0 * eta * a.d + eta^2 * a.dd)
    (eta=eta, rho=scale * eta, P=p, Z=z, a=a.v, dP_deta=dp)
end

function _bisect(f, lo::Float64, hi::Float64)
    fl = f(lo)
    fh = f(hi)
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    isfinite(fl) && isfinite(fh) && signbit(fl) != signbit(fh) ||
        throw(ArgumentError("internal root bracket is invalid"))
    for _ in 1:110
        mid = lo + 0.5 * (hi - lo)
        fm = f(mid)
        fm == 0.0 && return mid
        if hi - lo <= 5.0e-13 * max(abs(mid), 1.0e-12)
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    lo + 0.5 * (hi - lo)
end

function _minimum(f, lo, hi)
    g = (sqrt(5.0) - 1.0) / 2.0
    c = hi - g * (hi - lo)
    d = lo + g * (hi - lo)
    fc = f(c)
    fd = f(d)
    for _ in 1:52
        if fc < fd
            hi = d
            d = c
            fd = fc
            c = hi - g * (hi - lo)
            fc = f(c)
        else
            lo = c
            c = d
            fc = fd
            d = lo + g * (hi - lo)
            fd = f(d)
        end
    end
    fc < fd ? c : d
end

struct Isotherm
    T::Float64
    x::Vector{Float64}
    model::Model
    scale::Float64
    # Mechanically stable monotone intervals: eta_lo, eta_hi, P_lo, P_hi.
    intervals::Vector{NTuple{4, Float64}}
end

function _isotherm(T, x, model)
    scale = _density_scale(T, x, model)
    point(e) = _point(T, x, model, scale, Float64(e))
    deriv(e) = point(e).dP_deta
    grid = vcat(0.0,
                exp.(range(log(1.0e-12), log(0.02); length=85)),
                collect(range(0.02, MAX_ETA; length=361))[2:end])
    ds = [deriv(e) for e in grid]
    all(isfinite, ds) ||
        throw(ArgumentError("nonfinite pressure derivative on the density domain"))
    turns = Float64[]
    for i in 1:(length(grid) - 1)
        ds[i] == 0.0 && push!(turns, grid[i])
        if signbit(ds[i]) != signbit(ds[i + 1])
            push!(turns, _bisect(deriv, grid[i], grid[i + 1]))
        end
    end

    # Refine sampled extrema, allowing a narrow pair of spinodals near
    # criticality to be found even when the sampled derivatives share a sign.
    for i in 2:(length(grid) - 1)
        if ds[i] > 0.0 && ds[i - 1] > 0.0 && ds[i + 1] > 0.0 &&
           ds[i] < min(ds[i - 1], ds[i + 1])
            e = _minimum(deriv, grid[i - 1], grid[i + 1])
            if deriv(e) < 0.0
                push!(turns, _bisect(deriv, grid[i - 1], e))
                push!(turns, _bisect(deriv, e, grid[i + 1]))
            end
        elseif ds[i] < 0.0 && ds[i - 1] < 0.0 && ds[i + 1] < 0.0 &&
               ds[i] > max(ds[i - 1], ds[i + 1])
            e = _minimum(z -> -deriv(z), grid[i - 1], grid[i + 1])
            if deriv(e) > 0.0
                push!(turns, _bisect(deriv, grid[i - 1], e))
                push!(turns, _bisect(deriv, e, grid[i + 1]))
            end
        end
    end
    sort!(turns)
    bounds = Float64[0.0]
    for e in turns
        if 0.0 < e < MAX_ETA &&
           e - bounds[end] > 1.0e-9 * max(abs(e), abs(bounds[end]), 1.0e-8)
            push!(bounds, e)
        end
    end
    push!(bounds, MAX_ETA)
    intervals = NTuple{4, Float64}[]
    for i in 1:(length(bounds) - 1)
        lo = bounds[i]
        hi = bounds[i + 1]
        if deriv(0.5 * (lo + hi)) > 0.0
            pl = point(lo).P
            ph = point(hi).P
            if isfinite(pl) && isfinite(ph) && ph > pl
                push!(intervals, (lo, hi, pl, ph))
            end
        end
    end
    Isotherm(T, copy(x), model, scale, intervals)
end

function _density_root(iso::Isotherm, P, interval)
    lo, hi, pl, ph = interval
    pl <= P <= ph || return nothing
    ideal = P / (R * iso.T * iso.scale)
    eta = lo < ideal < hi ? ideal : 0.5 * (lo + hi)
    point(e) = _point(iso.T, iso.x, iso.model, iso.scale, Float64(e))
    last = point(eta)
    for _ in 1:100
        last = point(eta)
        f = last.P - P
        if abs(f) <= 3.0e-11 * P && last.dP_deta > 0.0
            return last
        end
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        trial = eta - f / last.dP_deta
        if !isfinite(trial) || !(lo < trial < hi)
            trial = lo + 0.5 * (hi - lo)
        end
        if trial == eta
            break
        end
        eta = trial
    end
    last = point(eta)
    abs(last.P - P) <= 1.0e-8 * P && last.dP_deta > 0.0 ? last : nothing
end

function _roots(iso::Isotherm, P)
    roots = NamedTuple[]
    for interval in iso.intervals
        root = _density_root(iso, P, interval)
        if root !== nothing
            if isempty(roots) ||
               abs(root.eta - roots[end].eta) >
               1.0e-10 * max(root.eta, roots[end].eta, 1.0e-12)
                push!(roots, root)
            end
        end
    end
    sort!(roots; by=r -> r.rho)
    roots
end

_gibbs_reduced(root) = root.a + root.Z - 1.0 - log(root.Z)

function _select_root(roots, phase)
    isempty(roots) && return nothing
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]
    roots[argmin([_gibbs_reduced(r) for r in roots])]
end

function _lnphi(T, rho, x, model, a, Z)
    n = length(x)
    ax = zeros(n)
    for k in 1:n
        xx = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        ax[k] = _helmholtz(T, rho, xx, model).d
    end
    common = a + Z - 1.0 - log(Z) - sum(x .* ax)
    ax .+ common
end

function _failed_state(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_V_J_mol_K=NaN, Sres_P_J_mol_K=NaN,
     Ures_J_mol=NaN, Gres_J_mol=NaN, lnphi=fill(NaN, n),
     converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed density.
External units are K, mol/m^3, Pa, and J/mol. The density may be zero.
A negative calculated pressure is allowed for a constrained homogeneous
state. Packing fractions at or above close packing are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    scale = _density_scale(T, xx, model)
    eta = rho / scale
    eta < MAX_ETA ||
        throw(ArgumentError("density reaches or exceeds the close-packing domain"))
    p = _point(T, xx, model, scale, eta)
    good = isfinite(p.P) && isfinite(p.Z) && isfinite(p.a)
    (P_Pa=p.P, Z=p.Z, Ares_J_mol=R * T * p.a,
     converged=good, eta=eta,
     dP_drho_Pa_m3_mol=p.dP_deta / scale,
     mechanically_stable=p.dP_deta > 0.0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous density equation. `phase` is "stable", "vapor",
or "liquid". Vapor and liquid select the lowest and highest mechanically
stable roots. Stable minimizes molar Gibbs energy among these roots
at the supplied composition; it does not perform a mixture flash.

`Sres_J_mol_K` is the residual entropy relative to an ideal gas at the
same T and density, matching the supplied public reference table.
`Sres_P_J_mol_K` uses an ideal gas at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xx = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    iso = _isotherm(T, xx, model)
    roots = _roots(iso, P)
    root = _select_root(roots, ph)
    root === nothing &&
        return _failed_state(n, "No mechanically stable density root in the domain")
    a = root.a
    Z = root.Z
    at = _helmholtz(Jet(T, 1.0, 0.0), root.rho, xx, model).d
    u = -R * T^2 * at
    h = u + R * T * (Z - 1.0)
    sv = -R * (a + T * at)
    sp = sv + R * log(Z)
    g = R * T * (a + Z - 1.0 - log(Z))
    lp = _lnphi(T, root.rho, xx, model, a, Z)
    good = all(isfinite, lp) &&
           all(isfinite, (a, Z, at, u, h, sv, sp, g)) &&
           abs(root.P - P) <= 1.0e-8 * P
    good || return _failed_state(n, "Nonfinite or unconverged thermodynamic state")
    (rho_mol_m3=root.rho,
     rho_mass_kg_m3=root.rho * sum(xx .* masses) * 1.0e-3,
     Z=Z, Ares_J_mol=R * T * a, Hres_J_mol=h,
     Sres_J_mol_K=sv, Sres_V_J_mol_K=sv,
     Sres_P_J_mol_K=sp, Ures_J_mol=u, Gres_J_mol=g,
     lnphi=lp, converged=true, eta=root.eta,
     dP_drho_Pa_m3_mol=root.dP_deta / iso.scale,
     density_root_count=length(roots), phase=ph)
end

function _saturation_result(iso, P)
    roots = _roots(iso, P)
    length(roots) >= 2 || return nothing
    vapor = roots[1]
    liquid = roots[end]
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing
    abs(_gibbs_reduced(liquid) - _gibbs_reduced(vapor)) <= 2.0e-7 ||
        return nothing
    (P=P, liquid=liquid, vapor=vapor)
end

# Pure-fluid coexistence is used only to initialize the mixture solver
# and to implement pure endpoints. No compound-specific information enters.
function _saturation(T, model)
    iso = _isotherm(T, [1.0], model)
    length(iso.intervals) >= 2 || return nothing
    vapor_interval = iso.intervals[1]
    liquid_interval = iso.intervals[end]
    low = max(0.0, vapor_interval[3], liquid_interval[3])
    high = min(vapor_interval[4], liquid_interval[4])
    high > low && high > 0.0 || return nothing
    width = high - low
    plow = max(low + 1.0e-9 * width, high * 1.0e-14)
    phigh = high - 1.0e-9 * width
    phigh > plow || return nothing
    function gap(logp)
        roots = _roots(iso, exp(logp))
        length(roots) >= 2 || return NaN
        _gibbs_reduced(roots[end]) - _gibbs_reduced(roots[1])
    end
    grid = collect(range(log(plow), log(phigh); length=72))
    previous_t = grid[1]
    previous_f = gap(previous_t)
    for t in grid
        f = gap(t)
        if isfinite(f) && abs(f) < 1.0e-10
            result = _saturation_result(iso, exp(t))
            result !== nothing && return result
        end
        if isfinite(f) && isfinite(previous_f) &&
           signbit(f) != signbit(previous_f)
            tstar = _bisect(gap, previous_t, t)
            result = _saturation_result(iso, exp(tstar))
            result !== nothing && return result
        end
        previous_t = t
        previous_f = f
    end
    nothing
end

function _logistic_pair(u)
    if u >= 0.0
        q = exp(-u)
        [1.0 / (1.0 + q), q / (1.0 + q)]
    else
        q = exp(u)
        [q / (1.0 + q), 1.0 / (1.0 + q)]
    end
end

function _logsumexp(a, b)
    z = max(a, b)
    z + log(exp(a - z) + exp(b - z))
end

function _bubble_eval(liquid_iso, logP, u)
    isfinite(logP) && isfinite(u) && abs(logP) < 690.0 &&
    abs(u) <= 690.0 || return nothing
    P = exp(logP)
    y = _logistic_pair(u)
    lroots = _roots(liquid_iso, P)
    isempty(lroots) && return nothing
    liquid = lroots[end]
    vapor_iso = _isotherm(liquid_iso.T, y, liquid_iso.model)
    vroots = _roots(vapor_iso, P)
    isempty(vroots) && return nothing
    vapor = vroots[1]
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing
    lpL = _lnphi(liquid_iso.T, liquid.rho, liquid_iso.x,
                 liquid_iso.model, liquid.a, liquid.Z)
    lpV = _lnphi(liquid_iso.T, vapor.rho, y,
                 liquid_iso.model, vapor.a, vapor.Z)
    residual = log.(liquid_iso.x) .+ lpL .- log.(y) .- lpV
    all(isfinite, residual) || return nothing
    (P=P, y=y, liquid=liquid, vapor=vapor,
     lnphiL=lpL, lnphiV=lpV, residual=residual,
     norm=maximum(abs.(residual)))
end

function _bubble_attempt(iso, logP, u)
    u = clamp(u, -690.0, 690.0)
    current = _bubble_eval(iso, logP, u)
    current === nothing && return nothing
    tolerance = 5.0e-9
    for iteration in 1:70
        if current.norm <= tolerance
            return (state=current, iterations=iteration)
        end

        directions = Tuple{Float64, Float64}[]
        h = 1.0e-4
        ep = _bubble_eval(iso, logP + h, u)
        hp = h
        if ep === nothing
            hp = -h
            ep = _bubble_eval(iso, logP + hp, u)
        end
        ey = _bubble_eval(iso, logP, clamp(u + h, -690.0, 690.0))
        hy = clamp(u + h, -690.0, 690.0) - u
        if ey === nothing || hy == 0.0
            hy = clamp(u - h, -690.0, 690.0) - u
            ey = _bubble_eval(iso, logP, u + hy)
        end
        if ep !== nothing && ey !== nothing && hy != 0.0
            j11 = (ep.residual[1] - current.residual[1]) / hp
            j21 = (ep.residual[2] - current.residual[2]) / hp
            j12 = (ey.residual[1] - current.residual[1]) / hy
            j22 = (ey.residual[2] - current.residual[2]) / hy
            determinant = j11 * j22 - j12 * j21
            if isfinite(determinant) && abs(determinant) > 1.0e-10
                r1, r2 = current.residual
                dp = (-j22 * r1 + j12 * r2) / determinant
                du = (j21 * r1 - j11 * r2) / determinant
                if isfinite(dp) && isfinite(du)
                    push!(directions, (clamp(dp, -2.5, 2.5),
                                       clamp(du, -6.0, 6.0)))
                end
            end
        end

        # Fugacity successive substitution is a fallback when the Newton
        # direction is ill-conditioned or crosses a phase boundary.
        lk = current.lnphiL .- current.lnphiV
        l1 = log(iso.x[1]) + lk[1]
        l2 = log(iso.x[2]) + lk[2]
        ssP = _logsumexp(l1, l2)
        ssU = l1 - l2 - u
        push!(directions, (clamp(ssP, -2.5, 2.5),
                           clamp(ssU, -6.0, 6.0)))
        accepted = false
        for direction in directions
            alpha = 1.0
            for _ in 1:11
                candidateP = logP + alpha * direction[1]
                candidateU = clamp(u + alpha * direction[2], -690.0, 690.0)
                candidate = _bubble_eval(iso, candidateP, candidateU)
                if candidate !== nothing &&
                   (candidate.norm < current.norm * (1.0 - 1.0e-4 * alpha) ||
                    candidate.norm <= tolerance)
                    logP = candidateP
                    u = candidateU
                    current = candidate
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    current.norm <= tolerance ? (state=current, iterations=70) : nothing
end

function _failed_bubble(x, message)
    (P_Pa=NaN, y_vapor=copy(x),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid equilibrium from equal component
fugacities and normalized vapor composition. Damped Newton iterations
use pressure and vapor composition as unknowns, with density roots solved
at each step. A result is accepted only for distinct mechanically stable
liquid and vapor densities. Pure endpoints are solved by pure coexistence.

Unsuccessful or single-phase calculations return `converged=false` and
NaN pressure/densities. This function does not calculate liquid-liquid
equilibrium or perform global phase-stability analysis.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n)
    masses = _masses(molar_mass_g_mol, n)

    if n == 1 || count(z -> z > 0.0, x) == 1
        i = findfirst(z -> z > 0.0, x)
        saturation = _saturation(T, _submodel(model, i))
        saturation === nothing &&
            return _failed_bubble(x, "No distinct pure-fluid coexistence found")
        return (P_Pa=saturation.P, y_vapor=copy(x),
                rho_liquid_mol_m3=saturation.liquid.rho,
                rho_vapor_mol_m3=saturation.vapor.rho,
                rho_liquid_kg_m3=saturation.liquid.rho * masses[i] * 1.0e-3,
                rho_vapor_kg_m3=saturation.vapor.rho * masses[i] * 1.0e-3,
                converged=true, fugacity_residual=[0.0 for _ in 1:n],
                iterations=0)
    end

    iso = _isotherm(T, x, model)
    estimates = zeros(2)
    for i in 1:2
        pure = _submodel(model, i)
        saturation = _saturation(T, pure)
        # For a supercritical component this characteristic pressure is
        # only a numerical starting estimate, never a reported property.
        estimates[i] = saturation === nothing ?
            0.05 * R * T * _density_scale(T, [1.0], pure) : saturation.P
    end
    guessP = sum(x .* estimates)
    isfinite(guessP) && guessP > 0.0 ||
        return _failed_bubble(x, "Could not construct a finite initial pressure")
    guessU = log(x[1]) + log(estimates[1]) -
             log(x[2]) - log(estimates[2])
    seeds = Tuple{Float64, Float64}[]
    for factor in (1.0, 0.2, 5.0, 0.04, 25.0, 0.008, 125.0)
        push!(seeds, (log(guessP) + log(factor), guessU))
    end
    for u in (-3.0, 0.0, 3.0), factor in (1.0, 0.2, 5.0)
        push!(seeds, (log(guessP) + log(factor), u))
    end

    for seed in seeds
        attempt = _bubble_attempt(iso, seed[1], seed[2])
        if attempt !== nothing
            result = attempt.state
            y = result.y ./ sum(result.y)
            return (P_Pa=result.P, y_vapor=y,
                    rho_liquid_mol_m3=result.liquid.rho,
                    rho_vapor_mol_m3=result.vapor.rho,
                    rho_liquid_kg_m3=result.liquid.rho *
                        sum(x .* masses) * 1.0e-3,
                    rho_vapor_kg_m3=result.vapor.rho *
                        sum(y .* masses) * 1.0e-3,
                    lnphi_liquid=result.lnphiL,
                    lnphi_vapor=result.lnphiV,
                    fugacity_residual=result.residual,
                    iterations=attempt.iterations, converged=true)
        end
    end
    _failed_bubble(x,
        "Bubble solver did not find distinct phases satisfying both fugacity equations")
end

end