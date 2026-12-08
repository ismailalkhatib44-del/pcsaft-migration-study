module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_END = ETA_MAX - 1.0e-10

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# Scalar forward differentiation. All derivatives are derivatives of the
# actual equations, rather than finite differences of a dimensional energy.
struct _Dual <: Number
    v::Float64
    d::Float64
end

Base.zero(::Type{_Dual}) = _Dual(0.0, 0.0)
Base.zero(::_Dual) = _Dual(0.0, 0.0)
Base.:+(a::_Dual, b::_Dual) = _Dual(a.v + b.v, a.d + b.d)
Base.:+(a::_Dual, b::Real) = _Dual(a.v + b, a.d)
Base.:+(a::Real, b::_Dual) = b + a
Base.:-(a::_Dual) = _Dual(-a.v, -a.d)
Base.:-(a::_Dual, b::_Dual) = _Dual(a.v - b.v, a.d - b.d)
Base.:-(a::_Dual, b::Real) = _Dual(a.v - b, a.d)
Base.:-(a::Real, b::_Dual) = _Dual(a - b.v, -b.d)
Base.:*(a::_Dual, b::_Dual) = _Dual(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_Dual, b::Real) = _Dual(a.v * b, a.d * b)
Base.:*(a::Real, b::_Dual) = b * a
Base.:/(a::_Dual, b::_Dual) =
    _Dual(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::_Dual, b::Real) = _Dual(a.v / b, a.d / b)
Base.:/(a::Real, b::_Dual) =
    _Dual(a / b.v, -(a / b.v) * b.d / b.v)
function Base.:^(a::_Dual, n::Integer)
    n == 0 && return _Dual(1.0, 0.0)
    return _Dual(a.v^n, n * a.v^(n - 1) * a.d)
end
Base.exp(a::_Dual) = _Dual(exp(a.v), exp(a.v) * a.d)
Base.log(a::_Dual) = _Dual(log(a.v), a.d / a.v)
Base.log1p(a::_Dual) = _Dual(log1p(a.v), a.d / (1.0 + a.v))
_value(a::_Dual) = a.v
_value(a::Real) = Float64(a)

# Gross and Sadowski (2001), Table 1. Tuple index 1 is polynomial degree 0.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585)

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    z = Float64.(collect(v))
    all(isfinite, z) || throw(ArgumentError("$name must contain finite values"))
    return z
end

function _parameters(x, m, sigma, epsilon, kij; masses=nothing)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(t -> t > 0.0, mm) && all(t -> t > 0.0, ss) &&
        all(t -> t > 0.0, ee) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(t -> t isa Real && isfinite(t), kij) ||
        throw(ArgumentError("kij must contain finite real values"))
    kk = Matrix{Float64}(kij)
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    molmass = nothing
    if masses !== nothing
        molmass = _vector(masses, "molar_mass_g_mol")
        length(molmass) == n ||
            throw(ArgumentError("molar masses must match the component count"))
        all(t -> t > 0.0, molmass) ||
            throw(ArgumentError("molar masses must be positive"))
        molmass .*= 1.0e-3
    end
    return xx, (m=mm, s=ss, e=ee, k=kk, M=molmass)
end

# Preparation also accepts unnormalized dual compositions, as required by
# unconstrained composition differentiation at fixed molecular density.
function _prepare(T, x, p)
    n = length(x)
    d = [p.s[i] * (1.0 - 0.12 * exp(-3.0 * p.e[i] / T)) for i in 1:n]
    q = [sum(x[i] * p.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mb = q[1]
    u = (mb - 1.0) / mb
    v = (mb - 2.0) / mb
    aa = [A0[j] + u * A1[j] + u * v * A2[j] for j in 1:7]
    bb = [B0[j] + u * B1[j] + u * v * B2[j] for j in 1:7]
    s1 = zero(T * x[1])
    s2 = zero(T * x[1])
    for i in 1:n, j in 1:n
        sigma = (p.s[i] + p.s[j]) / 2.0
        eij = sqrt(p.e[i] * p.e[j]) * (1.0 - p.k[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sigma^3
        s1 += w * eij
        s2 += w * eij^2
    end
    return (d=d, q=q, mb=mb, aa=aa, bb=bb,
            s1=s1, s2=s2, x=x, m=p.m)
end

function _poly(a, eta)
    z = a[7]
    for j in 6:-1:1
        z = z * eta + a[j]
    end
    return z
end

function _eta_poly_derivative(a, eta)
    z = 7.0 * a[7]
    for j in 6:-1:1
        z = z * eta + j * a[j]
    end
    return z
end

# Density is mol/m3. Internal molecular density is molecules/angstrom^3.
# Moment-ratio forms of A.6 and A.26 avoid divisions by density, including
# at the zero-density endpoint used by the root bracketing algorithm.
function _terms(rho, c)
    number_density = rho * (N_A * ANGSTROM3)
    eta = (pi / 6.0) * number_density * c.q[4]
    zeta2 = (pi / 6.0) * number_density * c.q[3]
    om = 1.0 - eta
    aratio = c.q[2] * c.q[3] / (c.q[1] * c.q[4])
    bratio = c.q[3]^3 / (c.q[1] * c.q[4]^2)
    ahs = 3.0 * aratio * eta / om +
          bratio * eta / om^2 + (bratio - 1.0) * log1p(-eta)
    zhs = eta / om + 3.0 * aratio * eta / om^2 +
          bratio * eta^2 * (3.0 - eta) / om^3
    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.x)
        t = c.d[i] / 2.0
        g = 1.0 / om + 3.0 * t * zeta2 / om^2 +
            2.0 * t^2 * zeta2^2 / om^3
        rhodg = eta / om^2 +
                t * (3.0 * zeta2 / om^2 + 6.0 * zeta2 * eta / om^3) +
                t^2 * (4.0 * zeta2^2 / om^3 +
                       6.0 * zeta2^2 * eta / om^4)
        chain = c.x[i] * (c.m[i] - 1.0)
        ahc -= chain * log(g)
        zhc -= chain * rhodg / g
    end
    f = (8.0 * eta - 2.0 * eta^2) / om^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + c.mb * f + (1.0 - c.mb) * g)
    c2 = -c1^2 * (
        c.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - c.mb) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3))
    i1 = _poly(c.aa, eta)
    i2 = _poly(c.bb, eta)
    j1 = _eta_poly_derivative(c.aa, eta)
    j2 = _eta_poly_derivative(c.bb, eta)
    adisp = -2.0 * pi * number_density * i1 * c.s1 -
             pi * number_density * c.mb * c1 * i2 * c.s2
    zdisp = -2.0 * pi * number_density * j1 * c.s1 -
             pi * number_density * c.mb * (c1 * j2 + c2 * eta * i2) * c.s2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

_scale(c) = (pi / 6.0) * N_A * ANGSTROM3 * _value(c.q[4])

function _pressure_eta(eta, T, c, scale)
    rho = eta / scale
    return R * T * rho * _terms(rho, c).Z
end

function _pdp(eta, T, c, scale)
    rho = _Dual(eta / scale, 1.0 / scale)
    pp = R * T * rho * _terms(rho, c).Z
    return pp.v, pp.d
end

function _bisect(f, lo, hi)
    fl = f(lo)
    fh = f(hi)
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    isfinite(fl) && isfinite(fh) && signbit(fl) != signbit(fh) ||
        throw(ConvergenceError("invalid root bracket"))
    for iteration in 1:110
        mid = (lo + hi) / 2.0
        fm = f(mid)
        isfinite(fm) || throw(ConvergenceError("nonfinite root residual"))
        if fm == 0.0 || hi - lo <= 2.0e-14 * max(abs(mid), 1.0e-4)
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

function _minimum_location(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for iteration in 1:52
        if fa < fb
            hi = b
            b, fb = a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo = a
            a, fa = b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

# Partition an isotherm at its spinodals. Refine sampled derivative minima
# as well as sign changes, to detect narrow loops near a critical point.
function _spinodals(T, c, scale)
    grid = vcat([0.0],
                exp.(collect(range(log(1.0e-13), log(0.01); length=65))),
                collect(range(0.01, ETA_END; length=321)))
    sort!(grid)
    unique!(grid)
    dp = [_pdp(e, T, c, scale)[2] for e in grid]
    all(isfinite, dp) ||
        throw(ConvergenceError("nonfinite pressure derivative on isotherm"))
    df(e) = _pdp(e, T, c, scale)[2]
    roots = Float64[]
    for i in 1:(length(grid) - 1)
        if dp[i] == 0.0
            push!(roots, grid[i])
        elseif signbit(dp[i]) != signbit(dp[i + 1])
            push!(roots, _bisect(df, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if dp[i] >= 0.0 && dp[i] < dp[i - 1] && dp[i] < dp[i + 1]
            e = _minimum_location(df, grid[i - 1], grid[i + 1])
            if df(e) < 0.0
                push!(roots, _bisect(df, grid[i - 1], e))
                push!(roots, _bisect(df, e, grid[i + 1]))
            end
        end
    end
    sort!(roots)
    clean = Float64[]
    for e in roots
        if 0.0 < e < ETA_END &&
           (isempty(clean) || abs(e - clean[end]) >
            1.0e-11 * max(e, clean[end], 1.0e-8))
            push!(clean, e)
        end
    end
    return clean
end

function _fluid(T, x, p)
    c = _prepare(T, x, p)
    scale = _scale(c)
    isfinite(scale) && scale > 0.0 ||
        throw(ConvergenceError("invalid density scale"))
    return (T=T, c=c, scale=scale, turns=_spinodals(T, c, scale))
end

function _solve_pressure(lo, hi, P, fluid)
    T, c, scale = fluid.T, fluid.c, fluid.scale
    fl = _pressure_eta(lo, T, c, scale) - P
    fh = _pressure_eta(hi, T, c, scale) - P
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    fl <= 0.0 && fh >= 0.0 ||
        throw(ConvergenceError("pressure root is not bracketed"))
    eta = (lo + hi) / 2.0
    for iteration in 1:110
        pp, dp = _pdp(eta, T, c, scale)
        residual = pp - P
        abs(residual) <= max(1.0e-7, 1.0e-11 * P) && return eta
        if residual < 0.0
            lo = eta
        else
            hi = eta
        end
        hi - lo <= 1.0e-13 * max(abs(eta), 1.0e-8) &&
            return (lo + hi) / 2.0
        proposal = eta - residual / dp
        if !isfinite(proposal) || proposal <= lo || proposal >= hi
            proposal = (lo + hi) / 2.0
        end
        eta = proposal
    end
    throw(ConvergenceError("pressure root iteration limit reached"))
end

function _density_roots(P, fluid)
    bounds = vcat([0.0], fluid.turns, [ETA_END])
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        _pdp((lo + hi) / 2.0, fluid.T, fluid.c, fluid.scale)[2] > 0.0 ||
            continue
        pl = _pressure_eta(lo, fluid.T, fluid.c, fluid.scale)
        ph = _pressure_eta(hi, fluid.T, fluid.c, fluid.scale)
        if pl <= P <= ph
            eta = _solve_pressure(lo, hi, P, fluid)
            rho = eta / fluid.scale
            actual = _pressure_eta(eta, fluid.T, fluid.c, fluid.scale)
            isfinite(rho) && rho > 0.0 &&
                abs(actual - P) <= max(1.0e-3, 1.0e-7 * P) ||
                throw(ConvergenceError("pressure root failed its final residual check"))
            if isempty(roots) || abs(rho - roots[end]) >
               1.0e-10 * max(rho, roots[end])
                push!(roots, rho)
            end
        end
    end
    return roots
end

function _gibbs(T, P, rho, c)
    a = _terms(rho, c).a
    z = P / (R * T * rho)
    return a + z - 1.0 - log(z)
end

function _select_density(P, fluid, phase)
    roots = _density_roots(P, fluid)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root below close packing"))
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    gbest = _gibbs(fluid.T, P, best, fluid.c)
    for rho in roots[2:end]
        g = _gibbs(fluid.T, P, rho, fluid.c)
        if g < gbest
            best, gbest = rho, g
        end
    end
    return best
end

function _chemical(T, P, rho, x, p, c)
    a = _terms(rho, c).a
    # The target pressure supplies Z after the independently checked density
    # solve; this avoids loss of relative accuracy in a small liquid pressure.
    z = P / (R * T * rho)
    n = length(x)
    if n == 1
        mu = [a + z - 1.0]
    else
        ax = Vector{Float64}(undef, n)
        for k in 1:n
            xd = [_Dual(x[i], i == k ? 1.0 : 0.0) for i in 1:n]
            cd = _prepare(T, xd, p)
            ax[k] = _terms(rho, cd).a.d
        end
        projection = sum(x[i] * ax[i] for i in 1:n)
        mu = [a + z - 1.0 + ax[i] - projection for i in 1:n]
    end
    return (a=a, Z=z, mu=mu, lnphi=[v - log(z) for v in mu])
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at a specified molecular
molar density. Negative calculated pressure is allowed on an EOS isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _positive(rho_mol_m3, "molar density")
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, xx, p)
    eta = rho * _scale(c)
    0.0 < eta < ETA_MAX ||
        throw(ArgumentError("density must give a packing fraction below close packing"))
    t = _terms(rho, c)
    P = R * T * rho * t.Z
    A = R * T * t.a
    all(isfinite, (P, t.Z, A)) ||
        throw(ConvergenceError("nonfinite EOS result"))
    return (P_Pa=P, Z=t.Z, Ares_J_mol=A, converged=true, eta=eta)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "stable", "vapor", or "liquid".
Sres_J_mol_K uses the same-T, same-density ideal-gas reference of the
supplied public table. Sres_PT_J_mol_K additionally supplies the same-T,
same-pressure entropy convention of Gross and Sadowski A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij;
                        masses=molar_mass_g_mol)
    fluid = _fluid(T, xx, p)
    rho = _select_density(P, fluid, ph)
    chem = _chemical(T, P, rho, xx, p, fluid.c)
    ct = _prepare(_Dual(T, 1.0), xx, p)
    at = _terms(rho, ct).a.d
    A = R * T * chem.a
    H = R * T * (-T * at + chem.Z - 1.0)
    Svt = -R * (chem.a + T * at)
    Spt = Svt + R * log(chem.Z)
    G = R * T * (chem.a + chem.Z - 1.0 - log(chem.Z))
    mass_density = rho * sum(xx[i] * p.M[i] for i in eachindex(xx))
    all(isfinite, (rho, chem.Z, A, H, Svt, Spt, G, mass_density)) &&
        all(isfinite, chem.lnphi) ||
        throw(ConvergenceError("nonfinite homogeneous-state result"))
    return (rho_mol_m3=rho, rho_kg_m3=mass_density, Z=chem.Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Svt,
            Sres_PT_J_mol_K=Spt, Gres_J_mol=G,
            lnphi=chem.lnphi, mu_res_over_RT=chem.mu,
            eta=rho * fluid.scale, converged=true)
end

function _single_parameters(p, i)
    return (m=[p.m[i]], s=[p.s[i]], e=[p.e[i]], k=zeros(1, 1),
            M=p.M === nothing ? nothing : [p.M[i]])
end

function _saturation_gap(P, fluid)
    roots = _density_roots(P, fluid)
    length(roots) >= 2 || return nothing
    rv, rl = first(roots), last(roots)
    rl > rv * (1.0 + 1.0e-6) || return nothing
    gap = _gibbs(fluid.T, P, rl, fluid.c) -
          _gibbs(fluid.T, P, rv, fluid.c)
    zl = P / (R * fluid.T * rl)
    zv = P / (R * fluid.T * rv)
    return (gap=gap, derivative=zl - zv, rhol=rl, rhov=rv)
end

# Pure saturation provides parameterized starting estimates for a binary
# bubble solve and handles the pure-composition endpoints.
function _pure_saturation(T, p)
    fluid = _fluid(T, [1.0], p)
    length(fluid.turns) >= 2 || return nothing
    pmax = _pressure_eta(first(fluid.turns), T, fluid.c, fluid.scale)
    pmin = _pressure_eta(last(fluid.turns), T, fluid.c, fluid.scale)
    pmax > max(pmin, 0.0) || return nothing
    width = pmax - max(pmin, 0.0)
    hi = pmax - 1.0e-9 * width
    lo = pmin > 0.0 ? pmin + 1.0e-9 * width : pmax * 1.0e-12
    lo > 0.0 && hi > lo || return nothing
    low = _saturation_gap(lo, fluid)
    high = _saturation_gap(hi, fluid)
    if pmin <= 0.0
        for iteration in 1:14
            low !== nothing && low.gap > 0.0 && break
            lo *= 0.01
            low = _saturation_gap(lo, fluid)
        end
    end
    low !== nothing && high !== nothing &&
        low.gap >= 0.0 && high.gap <= 0.0 || return nothing
    a, b = log(lo), log(hi)
    lp = (a + b) / 2.0
    for iteration in 1:90
        P = exp(lp)
        ev = _saturation_gap(P, fluid)
        ev === nothing && return nothing
        if abs(ev.gap) <= 2.0e-10
            return (P=P, rhol=ev.rhol, rhov=ev.rhov)
        end
        if ev.gap > 0.0
            a = lp
        else
            b = lp
        end
        candidate = lp - ev.gap / ev.derivative
        lp = isfinite(candidate) && a < candidate < b ?
             candidate : (a + b) / 2.0
    end
    return nothing
end

function _vapor_composition(w)
    t = exp(-abs(w))
    return w >= 0.0 ? [1.0 / (1.0 + t), t / (1.0 + t)] :
                      [t / (1.0 + t), 1.0 / (1.0 + t)]
end

function _bubble_eval(T, lp, w, x, xf, p)
    isfinite(lp) && isfinite(w) && abs(lp) < 100.0 && abs(w) < 100.0 ||
        return nothing
    P = exp(lp)
    y = _vapor_composition(w)
    yf = _fluid(T, y, p)
    liquid_roots = _density_roots(P, xf)
    vapor_roots = _density_roots(P, yf)
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    rl = last(liquid_roots)
    rv = first(vapor_roots)
    rl > rv * (1.0 + 1.0e-6) || return nothing
    cl = _chemical(T, P, rl, x, p, xf.c)
    cv = _chemical(T, P, rv, y, p, yf.c)
    residual = (log(x[1]) + cl.lnphi[1] - log(y[1]) - cv.lnphi[1],
                log(x[2]) + cl.lnphi[2] - log(y[2]) - cv.lnphi[2])
    all(isfinite, residual) || return nothing
    return (r=residual, P=P, y=y, rhol=rl, rhov=rv)
end

_rnorm(ev) = max(abs(ev.r[1]), abs(ev.r[2]))

function _bubble_column(T, lp, w, x, xf, p, ev, column)
    h = 1.0e-4
    plus = column == 1 ? _bubble_eval(T, lp + h, w, x, xf, p) :
                         _bubble_eval(T, lp, w + h, x, xf, p)
    minus = column == 1 ? _bubble_eval(T, lp - h, w, x, xf, p) :
                          _bubble_eval(T, lp, w - h, x, xf, p)
    if plus !== nothing && minus !== nothing
        return ((plus.r[1] - minus.r[1]) / (2.0 * h),
                (plus.r[2] - minus.r[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.r[1] - ev.r[1]) / h, (plus.r[2] - ev.r[2]) / h)
    elseif minus !== nothing
        return ((ev.r[1] - minus.r[1]) / h, (ev.r[2] - minus.r[2]) / h)
    end
    return nothing
end

function _bubble_linesearch(T, lp, w, x, xf, p, ev, dl, dw)
    bound = max(1.0, abs(dl) / 2.0, abs(dw) / 4.0)
    dl /= bound
    dw /= bound
    alpha = 1.0
    for iteration in 1:17
        nextlp, nextw = lp + alpha * dl, w + alpha * dw
        trial = _bubble_eval(T, nextlp, nextw, x, xf, p)
        if trial !== nothing &&
           _rnorm(trial) < _rnorm(ev) * (1.0 - 1.0e-4 * alpha)
            return (lp=nextlp, w=nextw, ev=trial)
        end
        alpha *= 0.5
    end
    return nothing
end

function _newton_bubble(T, x, xf, p, lp, w)
    ev = _bubble_eval(T, lp, w, x, xf, p)
    ev === nothing && return nothing
    for iteration in 1:65
        if _rnorm(ev) < 2.0e-8
            # Exclude the universal equal-composition, equal-density solution.
            ev.rhol > ev.rhov * (1.0 + 1.0e-4) || return nothing
            return ev
        end
        col1 = _bubble_column(T, lp, w, x, xf, p, ev, 1)
        col2 = _bubble_column(T, lp, w, x, xf, p, ev, 2)
        accepted = nothing
        if col1 !== nothing && col2 !== nothing
            a, c = col1
            b, d = col2
            determinant = a * d - b * c
            if isfinite(determinant) &&
               abs(determinant) > 1.0e-13 * max(abs(a * d), abs(b * c), 1.0e-6)
                dl = (-ev.r[1] * d + b * ev.r[2]) / determinant
                dw = (c * ev.r[1] - a * ev.r[2]) / determinant
                accepted = _bubble_linesearch(T, lp, w, x, xf, p, ev, dl, dw)
            end
        end
        if accepted === nothing
            dl = (ev.r[1] + ev.r[2]) / 2.0
            dw = ev.r[1] - ev.r[2]
            accepted = _bubble_linesearch(T, lp, w, x, xf, p, ev, dl, dw)
        end
        accepted === nothing && return nothing
        lp, w, ev = accepted.lp, accepted.w, accepted.ev
    end
    return nothing
end

function _bubble_failure(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_success(P, y, rl, rv, residual)
    return (P_Pa=P, y_vapor=y ./ sum(y),
            rho_liquid_mol_m3=rl, rho_vapor_mol_m3=rv,
            converged=true, log_fugacity_residual=residual)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a nontrivial binary vapor-liquid bubble point using equality of both
component fugacities. Pure endpoints and one-component saturation are
also supported. An unsuccessful search returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij;
                       masses=molar_mass_g_mol)
    n = length(x)
    try
        if n == 1 || any(t -> t == 0.0, x)
            i = n == 1 ? 1 : (x[1] > 0.0 ? 1 : 2)
            sat = _pure_saturation(T, _single_parameters(p, i))
            sat === nothing &&
                return _bubble_failure(n, "no separated pure saturation solution found")
            return _bubble_success(sat.P, copy(x), sat.rhol, sat.rhov, 0.0)
        end
        xf = _fluid(T, x, p)
        guesses = Vector{Float64}(undef, 2)
        for i in 1:2
            single = _single_parameters(p, i)
            sat = _pure_saturation(T, single)
            if sat === nothing
                c = _prepare(T, [1.0], single)
                guesses[i] = max(1.0e-8,
                    R * T / _scale(c) * exp(-3.5 * p.e[i] / T))
            else
                guesses[i] = sat.P
            end
        end
        initial_pressure = x[1] * guesses[1] + x[2] * guesses[2]
        initial_w = log(x[1]) + log(guesses[1]) -
                    log(x[2]) - log(guesses[2])
        for factor in (1.0, 0.5, 2.0, 0.1, 5.0, 0.02, 10.0)
            ev = _newton_bubble(T, x, xf, p,
                               log(initial_pressure * factor), initial_w)
            if ev !== nothing
                return _bubble_success(ev.P, ev.y, ev.rhol, ev.rhov, _rnorm(ev))
            end
        end
        for factor in (1.0, 0.2, 5.0), w in
            (log(x[1]) - log(x[2]), 0.0, 3.0, -3.0)
            ev = _newton_bubble(T, x, xf, p,
                               log(initial_pressure * factor), w)
            if ev !== nothing
                return _bubble_success(ev.P, ev.y, ev.rhol, ev.rhov, _rnorm(ev))
            end
        end
        return _bubble_failure(n,
            "no separated vapor-liquid solution converged; the state may be above its phase envelope")
    catch err
        if err isa ConvergenceError
            return _bubble_failure(n, err.message)
        end
        rethrow()
    end
end

end