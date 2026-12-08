module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_PER_MOLAR = AVOGADRO * 1.0e-30
const ETA_MAX = 1.0 - 1.0e-9

# Gross and Sadowski (2001), Table 1. Each row contains orders 0, 1, 2
# in the mean-chain-length interpolation, for one packing-fraction power.
const A_TABLE = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B_TABLE = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# A small, internal second-order forward differentiator. Hessians use
# column-major order. N=1 serves density inversion; N=4 serves thermodynamics.
struct _Jet{N,L} <: Number
    v::Float64
    g::NTuple{N,Float64}
    h::NTuple{L,Float64}
end

function _constant(a::_Jet{N,L}, v::Real) where {N,L}
    _Jet{N,L}(Float64(v), ntuple(i -> 0.0, N), ntuple(i -> 0.0, L))
end

function _variable(v::Real, index::Int, ::Val{N}) where {N}
    _Jet{N,N*N}(Float64(v), ntuple(i -> i == index ? 1.0 : 0.0, N),
               ntuple(i -> 0.0, N*N))
end

function Base.:+(a::_Jet{N,L}, b::_Jet{N,L}) where {N,L}
    _Jet{N,L}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N),
               ntuple(i -> a.h[i] + b.h[i], L))
end
Base.:+(a::_Jet, b::Real) = a + _constant(a, b)
Base.:+(a::Real, b::_Jet) = b + a

function Base.:-(a::_Jet{N,L}) where {N,L}
    _Jet{N,L}(-a.v, ntuple(i -> -a.g[i], N), ntuple(i -> -a.h[i], L))
end
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = _constant(b, a) - b

function Base.:*(a::_Jet{N,L}, b::_Jet{N,L}) where {N,L}
    g = ntuple(i -> a.g[i]*b.v + a.v*b.g[i], N)
    h = ntuple(k -> begin
        i = mod(k-1, N) + 1
        j = div(k-1, N) + 1
        a.h[k]*b.v + a.v*b.h[k] + a.g[i]*b.g[j] + a.g[j]*b.g[i]
    end, L)
    _Jet{N,L}(a.v*b.v, g, h)
end
Base.:*(a::_Jet, b::Real) = a * _constant(a, b)
Base.:*(a::Real, b::_Jet) = b * a

function _unary(a::_Jet{N,L}, v::Float64, first::Float64,
                second::Float64) where {N,L}
    g = ntuple(i -> first*a.g[i], N)
    h = ntuple(k -> begin
        i = mod(k-1, N) + 1
        j = div(k-1, N) + 1
        first*a.h[k] + second*a.g[i]*a.g[j]
    end, L)
    _Jet{N,L}(v, g, h)
end

Base.inv(a::_Jet) = _unary(a, 1.0/a.v, -1.0/a.v^2, 2.0/a.v^3)
Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * (1.0/Float64(b))
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _constant(a, 1.0)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    _unary(a, a.v^n, Float64(n)*a.v^(n-1),
           Float64(n*(n-1))*a.v^(n-2))
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    _unary(a, v, v, v)
end
Base.log(a::_Jet) = _unary(a, log(a.v), 1.0/a.v, -1.0/a.v^2)
Base.log1p(a::_Jet) = _unary(a, log1p(a.v), 1.0/(1.0+a.v),
                            -1.0/(1.0+a.v)^2)

_h(a::_Jet{4,16}, i::Int, j::Int) = a.h[i + 4*(j-1)]

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    v
end

function _parameters(T, x, m, sigma, epsilon, kij; masses=nothing)
    t = _positive(T, "temperature")
    for (v, label) in ((x, "composition"), (m, "segment counts"),
                       (sigma, "segment diameters"), (epsilon, "segment energies"))
        v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    end
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(length(v) == n for v in (m, sigma, epsilon)) ||
        throw(ArgumentError("component vectors must have equal lengths"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))

    z = Float64.(collect(x))
    all(v -> isfinite(v) && v >= 0.0, z) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(z)
    isfinite(total) && abs(total-1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    z ./= total

    mm = [_positive(v, "segment count") for v in m]
    ss = [_positive(v, "segment diameter in angstrom") for v in sigma]
    ee = [_positive(v, "epsilon/k in kelvin") for v in epsilon]
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(kk[i,i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i,i] = 0.0
        for j in (i+1):n
            abs(kk[i,j]-kk[j,i]) <=
                1.0e-12*max(1.0, abs(kk[i,j]), abs(kk[j,i])) ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i,j]+kk[j,i])/2.0
            kk[i,j] = value
            kk[j,i] = value
        end
    end

    mw = nothing
    if masses !== nothing
        masses isa AbstractVector ||
            throw(ArgumentError("molar masses must be a vector"))
        length(masses) == n ||
            throw(ArgumentError("molar masses must match the component count"))
        mw = [_positive(v, "molar mass in g/mol")*1.0e-3 for v in masses]
    end
    t, z, mm, ss, ee, kk, mw
end

function _coefficients(mbar, table)
    f1 = (mbar-1.0)/mbar
    f2 = f1*(mbar-2.0)/mbar
    ntuple(i -> table[i][1] + f1*table[i][2] + f2*table[i][3], 7)
end

function _polynomial(eta, coefficients)
    value = coefficients[7]
    for i in 6:-1:1
        value = value*eta + coefficients[i]
    end
    value
end

function _energies(x, m, sigma, epsilon, kij)
    first = 0.0
    second = 0.0
    for i in eachindex(x), j in eachindex(x)
        diameter = (sigma[i]+sigma[j])/2.0
        energy = sqrt(epsilon[i]*epsilon[j])*(1.0-kij[i,j])
        weight = x[i]*x[j]*m[i]*m[j]*diameter^3
        first = first + weight*energy
        second = second + weight*energy^2
    end
    first, second
end

# One equation kernel is shared by fixed-density properties and inversion.
# q1=s1*s2/(s0*s3), q2=s2^3/(s0*s3^2). Rewriting the BMCSL
# hard-sphere term this way removes divisions by density at dilution.
function _terms(eta, zeta2, mbar, q1, q2, r, x, m, d, aa, bb, e1, e2)
    u = 1.0-eta
    ahs = 3.0*eta*q1/u + eta*q2/u^2 + (q2-1.0)*log1p(-eta)
    ahc = mbar*ahs
    for i in eachindex(x)
        halfd = d[i]/2.0
        gminusone = eta/u + 3.0*halfd*zeta2/u^2 +
                    2.0*halfd^2*zeta2^2/u^3
        ahc = ahc - x[i]*(m[i]-1.0)*log1p(gminusone)
    end
    c1 = inv(1.0 + mbar*(8.0*eta-2.0*eta^2)/u^4 +
             (1.0-mbar)*(20.0*eta-27.0*eta^2+12.0*eta^3-2.0*eta^4)/
             (u^2*(2.0-eta)^2))
    i1 = _polynomial(eta, aa)
    i2 = _polynomial(eta, bb)
    adisp = -2.0*pi*r*i1*e1 - pi*r*mbar*c1*i2*e2
    ahc + adisp
end

function _alpha(r, T, x, m, sigma, epsilon, kij)
    d = [sigma[i]*(1.0-0.12*exp(-3.0*epsilon[i]/T)) for i in eachindex(x)]
    moments = ntuple(k -> begin
        value = 0.0
        for i in eachindex(x)
            value = value + x[i]*m[i]*d[i]^(k-1)
        end
        value
    end, 4)
    s0, s1, s2, s3 = moments
    eta = pi*r*s3/6.0
    zeta2 = pi*r*s2/6.0
    q1 = s1*s2/(s0*s3)
    q2 = s2^3/(s0*s3^2)
    aa = _coefficients(s0, A_TABLE)
    bb = _coefficients(s0, B_TABLE)
    e1, e2 = _energies(x, m, sigma, epsilon, kij)
    _terms(eta, zeta2, s0, q1, q2, r, x, m, d, aa, bb, e1/T, e2/T^2)
end

struct _Context
    T::Float64
    x::Vector{Float64}
    m::Vector{Float64}
    d::Vector{Float64}
    mbar::Float64
    s2::Float64
    s3::Float64
    q1::Float64
    q2::Float64
    aa::NTuple{7,Float64}
    bb::NTuple{7,Float64}
    e1::Float64
    e2::Float64
    keta::Float64
end

function _context(T, x, m, sigma, epsilon, kij)
    d = [sigma[i]*(1.0-0.12*exp(-3.0*epsilon[i]/T)) for i in eachindex(x)]
    moments = ntuple(k -> sum(x[i]*m[i]*d[i]^(k-1) for i in eachindex(x)), 4)
    s0, s1, s2, s3 = moments
    e1, e2 = _energies(x, m, sigma, epsilon, kij)
    _Context(T, x, m, d, s0, s2, s3, s1*s2/(s0*s3),
             s2^3/(s0*s3^2), _coefficients(s0, A_TABLE),
             _coefficients(s0, B_TABLE), e1/T, e2/T^2,
             pi*NUMBER_PER_MOLAR*s3/6.0)
end

function _eos_eta(ctx::_Context, eta::Float64)
    e = _variable(eta, 1, Val(1))
    r = 6.0*e/(pi*ctx.s3)
    zeta2 = e*ctx.s2/ctx.s3
    a = _terms(e, zeta2, ctx.mbar, ctx.q1, ctx.q2, r, ctx.x, ctx.m,
               ctx.d, ctx.aa, ctx.bb, ctx.e1, ctx.e2)
    z = 1.0 + eta*a.g[1]
    slope = 1.0 + 2.0*eta*a.g[1] + eta^2*a.h[1]
    (pstar=eta*z, Z=z, a=a.v, slope=slope)
end

_opposite(a, b) = signbit(a) != signbit(b)

function _bisect(f, lower::Float64, upper::Float64)
    fl = f(lower)
    fu = f(upper)
    isfinite(fl) && isfinite(fu) ||
        throw(ErrorException("nonfinite value in root bracket"))
    fl == 0.0 && return lower
    fu == 0.0 && return upper
    _opposite(fl, fu) || throw(ErrorException("root is not bracketed"))
    for iteration in 1:110
        middle = lower + (upper-lower)/2.0
        (middle == lower || middle == upper) && return middle
        fm = f(middle)
        isfinite(fm) || throw(ErrorException("nonfinite value during root search"))
        fm == 0.0 && return middle
        if _opposite(fl, fm)
            upper = middle
        else
            lower = middle
            fl = fm
        end
    end
    lower + (upper-lower)/2.0
end

function _minimum_location(f, lower, upper)
    ratio = (sqrt(5.0)-1.0)/2.0
    c = upper-ratio*(upper-lower)
    d = lower+ratio*(upper-lower)
    fc, fd = f(c), f(d)
    for iteration in 1:45
        if fc < fd
            upper, d, fd = d, c, fc
            c = upper-ratio*(upper-lower)
            fc = f(c)
        else
            lower, c, fc = c, d, fd
            d = lower+ratio*(upper-lower)
            fd = f(d)
        end
    end
    (lower+upper)/2.0
end

# Locate extrema before solving P(rho)=Ptarget. This retains separate
# vapor and liquid branches, including metastable homogeneous states.
function _spinodals(ctx)
    grid = Float64[0.0]
    append!(grid, exp.(collect(range(log(1.0e-12), log(0.01), length=65))))
    append!(grid, collect(range(0.01, 0.85, length=641)))
    append!(grid, collect(range(0.85, 0.999, length=129)))
    append!(grid, [0.9999, 0.99999, 0.999999, 0.99999999, ETA_MAX])
    sort!(grid)
    unique!(grid)
    derivative = q -> _eos_eta(ctx, q).slope
    slopes = [derivative(q) for q in grid]
    all(isfinite, slopes) ||
        throw(ErrorException("EOS derivative is nonfinite in the density domain"))

    # Refine local minima to avoid losing a narrow negative-slope interval
    # close to a critical point.
    extra = Float64[]
    for i in 2:(length(grid)-1)
        if slopes[i] < slopes[i-1] && slopes[i] < slopes[i+1]
            push!(extra, _minimum_location(derivative, grid[i-1], grid[i+1]))
        end
    end
    append!(grid, extra)
    sort!(grid)
    unique!(grid)
    slopes = [derivative(q) for q in grid]
    roots = Float64[]
    for i in 1:(length(grid)-1)
        left, right = grid[i], grid[i+1]
        dl, dr = slopes[i], slopes[i+1]
        if dl == 0.0 && left > 0.0
            push!(roots, left)
        elseif _opposite(dl, dr)
            push!(roots, _bisect(derivative, left, right))
        end
    end
    sort!(roots)
    unique!(roots)
    roots
end

function _eta_roots(ctx, P, spinodals)
    target = (P/(R*ctx.T))*ctx.keta
    f = q -> _eos_eta(ctx, q).pstar-target
    bounds = vcat(0.0, spinodals, ETA_MAX)
    roots = Float64[]
    for i in 1:(length(bounds)-1)
        lower, upper = bounds[i], bounds[i+1]
        _eos_eta(ctx, (lower+upper)/2.0).slope > 0.0 || continue
        fl, fu = f(lower), f(upper)
        isfinite(fl) && isfinite(fu) || continue
        eta = if fl == 0.0
            lower
        elseif fu == 0.0
            upper
        elseif _opposite(fl, fu)
            _bisect(f, lower, upper)
        else
            continue
        end
        eta > 0.0 || continue
        value = _eos_eta(ctx, eta)
        value.slope > 0.0 && value.Z > 0.0 || continue
        if all(abs(eta-q) > 1.0e-10*max(eta, q, 1.0e-12) for q in roots)
            push!(roots, eta)
        end
    end
    sort!(roots)
    roots
end

function _choose_eta(ctx, roots, phase)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    bestg = Inf
    for eta in roots
        value = _eos_eta(ctx, eta)
        g = value.a + value.Z-1.0-log(value.Z)
        if g < bestg
            bestg, best = g, eta
        end
    end
    best
end

# Derivatives are taken with respect to number density, temperature,
# and the two independent, unnormalized composition coordinates.
# Chemical potentials project the composition gradient onto sum(x)=1.
function _point(r, T, x, m, sigma, epsilon, kij)
    isfinite(r) && r > 0.0 || return nothing
    s3 = sum(x[i]*m[i]*
             (sigma[i]*(1.0-0.12*exp(-3.0*epsilon[i]/T)))^3
             for i in eachindex(x))
    eta = pi*r*s3/6.0
    isfinite(eta) && 0.0 < eta < 1.0 || return nothing
    rr = _variable(r, 1, Val(4))
    tt = _variable(T, 2, Val(4))
    xx = [_variable(x[i], i+2, Val(4)) for i in eachindex(x)]
    a = _alpha(rr, tt, xx, m, sigma, epsilon, kij)
    isfinite(a.v) && all(isfinite, a.g) && all(isfinite, a.h) || return nothing
    z = 1.0+r*a.g[1]
    isfinite(z) && z > 0.0 || return nothing
    average_gradient = sum(x[i]*a.g[i+2] for i in eachindex(x))
    mu = [a.v+z-1.0+a.g[i+2]-average_gradient for i in eachindex(x)]
    lnphi = [v-log(z) for v in mu]
    rho = r/NUMBER_PER_MOLAR
    p = rho*R*T*z
    slope = 1.0+2.0*r*a.g[1]+r^2*_h(a, 1, 1)
    all(isfinite, lnphi) && isfinite(p) && isfinite(slope) || return nothing
    (r=r, rho=rho, eta=eta, Z=z, P=p, a=a, mu=mu, lnphi=lnphi, slope=slope)
end

function _failed_state(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
     Hres_J_mol=NaN, Sres_J_mol_K=NaN, lnphi=fill(NaN, n),
     converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at an explicit molar density.
Returns pressure, total compressibility factor, residual molar Helmholtz
energy, the pressure derivative, and a convergence flag. Fixed-density
evaluation also permits mechanically unstable states within 0 < eta < 1.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, z, mm, ss, ee, kk, _ = _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _positive(rho_mol_m3, "molar density")
    ctx = _context(T, z, mm, ss, ee, kk)
    eta = rho*ctx.keta
    isfinite(eta) && 0.0 < eta < 1.0 ||
        throw(DomainError(eta, "packing fraction must lie strictly between zero and one"))
    value = _eos_eta(ctx, eta)
    pressure = rho*R*T*value.Z
    helmholtz = R*T*value.a
    ok = all(isfinite, (pressure, value.Z, helmholtz, value.slope))
    (P_Pa=pressure, Z=value.Z, Ares_J_mol=helmholtz,
     dP_drho_Pa_m3_mol=R*T*value.slope, eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density mechanically stable root for "vapor", the
highest-density root for "liquid", or the homogeneous root with the
smallest molar Gibbs energy for "stable".

Ares and Sres use the ideal gas at the same T and molar density as reference.
Hres uses the ideal gas at the same T. lnphi uses the same T and P reference.
The optional Sres_TP output supplies the same-T-and-P entropy departure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, z, mm, ss, ee, kk, mw = _parameters(
        T_K, x, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    P = _positive(P_Pa, "pressure")
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    selected = lowercase(String(phase))
    selected in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    ctx = _context(T, z, mm, ss, ee, kk)
    spins = _spinodals(ctx)
    roots = _eta_roots(ctx, P, spins)
    isempty(roots) && return _failed_state(length(z), "no mechanically stable density root")
    eta = _choose_eta(ctx, roots, selected)
    rho = eta/ctx.keta
    point = _point(rho*NUMBER_PER_MOLAR, T, z, mm, ss, ee, kk)
    point === nothing && return _failed_state(length(z), "nonfinite thermodynamic state")
    a = point.a
    Ares = R*T*a.v
    Ures = -R*T^2*a.g[2]
    Hres = Ures+R*T*(point.Z-1.0)
    Sres = -R*(a.v+T*a.g[2])
    SresTP = Sres+R*log(point.Z)
    Gres = R*T*sum(z[i]*point.lnphi[i] for i in eachindex(z))
    mass = point.rho*sum(z[i]*mw[i] for i in eachindex(z))
    tolerance = max(2.0e-9*P, 1.0e-11*R*T*point.rho)
    ok = abs(point.P-P) <= tolerance &&
         all(isfinite, (Ares, Ures, Hres, Sres, SresTP, Gres, mass))
    (rho_mol_m3=point.rho, rho_mass_kg_m3=mass, Z=point.Z,
     Ares_J_mol=Ares, Hres_J_mol=Hres, Sres_J_mol_K=Sres,
     Ures_J_mol=Ures, Sres_TP_J_mol_K=SresTP, Gres_J_mol=Gres,
     lnphi=point.lnphi, mures_RT=point.mu, eta=point.eta,
     P_calculated_Pa=point.P, dP_drho_Pa_m3_mol=R*T*point.slope,
     density_root_count=length(roots), converged=ok,
     message=ok ? "converged" : "pressure or property verification failed")
end

# Pure-fluid saturation is used for binary endpoints and initialization.
# It solves equality of Gibbs energy on distinct stable density branches.
function _saturation(T, m, sigma, epsilon)
    ctx = _context(T, [1.0], [m], [sigma], [epsilon], zeros(1,1))
    spins = _spinodals(ctx)
    length(spins) >= 2 || return nothing
    scale = R*T/ctx.keta
    pmax = scale*_eos_eta(ctx, first(spins)).pstar
    pmin = scale*_eos_eta(ctx, last(spins)).pstar
    pmax > max(pmin, 0.0) || return nothing
    low = max(pmax*1.0e-12, pmin+1.0e-9*(pmax-pmin))
    high = pmax-1.0e-9*(pmax-max(pmin, 0.0))
    0.0 < low < high || return nothing
    function difference(logp)
        roots = _eta_roots(ctx, exp(logp), spins)
        length(roots) >= 2 || return NaN
        liquid = _eos_eta(ctx, last(roots))
        vapor = _eos_eta(ctx, first(roots))
        liquid.a+liquid.Z-1.0-log(liquid.Z) -
            (vapor.a+vapor.Z-1.0-log(vapor.Z))
    end
    logs = collect(range(log(low), log(high), length=65))
    previous = logs[1]
    fp = difference(previous)
    for current in logs[2:end]
        fc = difference(current)
        if isfinite(fp) && isfinite(fc) && (fp == 0.0 || fc == 0.0 || _opposite(fp, fc))
            lp = fp == 0.0 ? previous :
                 fc == 0.0 ? current : _bisect(difference, previous, current)
            p = exp(lp)
            roots = _eta_roots(ctx, p, spins)
            length(roots) >= 2 || return nothing
            abs(difference(lp)) <= 1.0e-7 || return nothing
            return (P=p, rhoL=last(roots)/ctx.keta, rhoV=first(roots)/ctx.keta)
        end
        previous, fp = current, fc
    end
    nothing
end

function _fractions(logit)
    if logit >= 0.0
        q = exp(-logit)
        return [1.0/(1.0+q), q/(1.0+q)]
    else
        q = exp(logit)
        return [q/(1.0+q), 1.0/(1.0+q)]
    end
end

function _normalized_logs(values)
    largest = maximum(values)
    weights = [max(exp(v-largest), 1.0e-300) for v in values]
    weights ./ sum(weights)
end

# Partial-pivot Gaussian elimination for the three-variable bubble solve.
function _solve_small(A, b)
    a = copy(A)
    rhs = copy(b)
    n = length(rhs)
    scale = maximum(abs.(a))
    isfinite(scale) && scale > 0.0 || return nothing
    for k in 1:n
        pivot = k
        for i in (k+1):n
            abs(a[i,k]) > abs(a[pivot,k]) && (pivot = i)
        end
        abs(a[pivot,k]) > 1.0e-14*scale || return nothing
        if pivot != k
            for j in 1:n
                a[k,j], a[pivot,j] = a[pivot,j], a[k,j]
            end
            rhs[k], rhs[pivot] = rhs[pivot], rhs[k]
        end
        for i in (k+1):n
            factor = a[i,k]/a[k,k]
            for j in k:n
                a[i,j] -= factor*a[k,j]
            end
            rhs[i] -= factor*rhs[k]
        end
    end
    answer = zeros(n)
    for i in n:-1:1
        value = rhs[i]
        for j in (i+1):n
            value -= a[i,j]*answer[j]
        end
        answer[i] = value/a[i,i]
    end
    all(isfinite, answer) ? answer : nothing
end

function _phi_derivatives(point, x)
    a, r, z = point.a, point.r, point.Z
    n = length(x)
    average_density = sum(x[j]*_h(a, 1, j+2) for j in 1:n)
    zrho = a.g[1]+r*_h(a, 1, 1)
    density = [r*(2.0*a.g[1]+r*_h(a, 1, 1)+_h(a, 1, i+2)-
                  average_density-zrho/z) for i in 1:n]
    composition = zeros(n,n)
    for i in 1:n, k in 1:n
        average = sum(x[j]*_h(a, j+2, k+2) for j in 1:n)
        composition[i,k] = r*_h(a, 1, k+2)*(1.0-1.0/z) +
                           _h(a, i+2, k+2)-average
    end
    density, composition
end

function _bubble_system(u, T, x, m, sigma, epsilon, kij)
    all(isfinite, u) || return nothing
    # Bounds prevent overflow in trial exponentials; they do not select a phase.
    all(v -> -700.0 < v < 700.0, u) || return nothing
    rL, rV = exp(u[1]), exp(u[2])
    rL > rV*(1.0+1.0e-6) || return nothing
    y = _fractions(u[3])
    all(v -> v > 0.0 && isfinite(v), y) || return nothing
    liquid = _point(rL, T, x, m, sigma, epsilon, kij)
    vapor = _point(rV, T, y, m, sigma, epsilon, kij)
    (liquid === nothing || vapor === nothing) && return nothing
    liquid.slope > 0.0 && vapor.slope > 0.0 || return nothing
    F = [log(liquid.P)-log(vapor.P),
         log(x[1])+liquid.lnphi[1]-log(y[1])-vapor.lnphi[1],
         log(x[2])+liquid.lnphi[2]-log(y[2])-vapor.lnphi[2]]
    all(isfinite, F) || return nothing
    dl, _ = _phi_derivatives(liquid, x)
    dv, cv = _phi_derivatives(vapor, y)
    dy = y[1]*y[2]
    J = zeros(3,3)
    J[1,1] = liquid.slope/liquid.Z
    J[1,2] = -vapor.slope/vapor.Z
    J[1,3] = -dy*rV*(_h(vapor.a, 1, 3)-_h(vapor.a, 1, 4))/vapor.Z
    for i in 1:2
        J[i+1,1] = dl[i]
        J[i+1,2] = -dv[i]
        ideal_derivative = i == 1 ? y[2] : -y[1]
        J[i+1,3] = -ideal_derivative-dy*(cv[i,1]-cv[i,2])
    end
    (F=F, J=J, liquid=liquid, vapor=vapor, y=y)
end

function _bubble_newton(T, x, m, sigma, epsilon, kij,
                        rhoL, rhoV, y, liquid_ctx, liquid_spins)
    u = [log(rhoL*NUMBER_PER_MOLAR), log(rhoV*NUMBER_PER_MOLAR),
         log(y[1])-log(y[2])]
    current = _bubble_system(u, T, x, m, sigma, epsilon, kij)
    current === nothing && return nothing
    for iteration in 1:90
        norm = maximum(abs.(current.F))
        if norm <= 2.0e-9
            pressure = exp((log(current.liquid.P)+log(current.vapor.P))/2.0)
            lr = _eta_roots(liquid_ctx, pressure, liquid_spins)
            vapor_ctx = _context(T, current.y, m, sigma, epsilon, kij)
            vr = _eta_roots(vapor_ctx, pressure, _spinodals(vapor_ctx))
            isempty(lr) && return nothing
            isempty(vr) && return nothing
            abs(current.liquid.eta-last(lr)) <= 1.0e-6*max(last(lr), 1.0e-10) ||
                return nothing
            abs(current.vapor.eta-first(vr)) <= 1.0e-6*max(first(vr), 1.0e-10) ||
                return nothing
            return (P_Pa=pressure, y_vapor=current.y,
                    rho_liquid_mol_m3=current.liquid.rho,
                    rho_vapor_mol_m3=current.vapor.rho,
                    lnphi_liquid=current.liquid.lnphi,
                    lnphi_vapor=current.vapor.lnphi,
                    fugacity_log_residual=norm, iterations=iteration,
                    converged=true, message="converged")
        end
        step = _solve_small(current.J, -current.F)
        step === nothing && return nothing
        limiter = max(1.0, abs(step[1]), abs(step[2]), abs(step[3])/4.0)
        step ./= limiter
        accepted = false
        fraction = 1.0
        for backtrack in 1:28
            trial_u = u + fraction*step
            trial = _bubble_system(trial_u, T, x, m, sigma, epsilon, kij)
            if trial !== nothing &&
               maximum(abs.(trial.F)) < norm*(1.0-1.0e-4*fraction)
                u, current = trial_u, trial
                accepted = true
                break
            end
            fraction *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

function _failed_bubble(message)
    (P_Pa=NaN, y_vapor=[NaN, NaN], rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, converged=false, message=message)
end

# This estimate supplies initialization only when pure saturation does not
# exist at T. Every accepted result is subsequently solved using the EOS.
function _volatility_guess(T, m, sigma, epsilon)
    tc = epsilon*(1.27+0.55*max(m-1.0, 0.0)^0.75)
    ctx = _context(tc, [1.0], [m], [sigma], [epsilon], zeros(1,1))
    pc = 0.30*R*tc*0.12/ctx.keta
    pc*exp(clamp(5.373*(1.0-tc/T), -100.0, 100.0))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point with equality of pressure and both
component fugacities. Distinct mechanically stable liquid and vapor
branches are required. Pure composition endpoints use pure saturation.
Returns converged=false if no admissible solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mm, ss, ee, kk, _ = _parameters(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        sat = _saturation(T, mm[i], ss[i], ee[i])
        sat === nothing && return _failed_bubble("pure endpoint has no saturation solution at this temperature")
        return (P_Pa=sat.P, y_vapor=copy(x), rho_liquid_mol_m3=sat.rhoL,
                rho_vapor_mol_m3=sat.rhoV, converged=true,
                message="pure endpoint saturation")
    end

    volatility = zeros(2)
    for i in 1:2
        sat = _saturation(T, mm[i], ss[i], ee[i])
        volatility[i] = sat === nothing ?
            _volatility_guess(T, mm[i], ss[i], ee[i]) : sat.P
    end
    all(v -> isfinite(v) && v > 0.0, volatility) ||
        return _failed_bubble("could not initialize bubble calculation")
    p0 = sum(x .* volatility)
    y0 = _normalized_logs([log(x[i])+log(volatility[i]) for i in 1:2])
    liquid_ctx = _context(T, x, mm, ss, ee, kk)
    liquid_spins = _spinodals(liquid_ctx)
    lower_pressure = isempty(liquid_spins) ? 0.0 :
        max(0.0, R*T/liquid_ctx.keta*
                 _eos_eta(liquid_ctx, last(liquid_spins)).pstar)

    factors = (1.0, 0.3, 3.0, 0.1, 10.0, 0.03, 0.01, 30.0, 0.003, 100.0)
    for factor in factors
        pressure = max(p0*factor, lower_pressure*1.0001+p0*1.0e-8)
        isfinite(pressure) && pressure > 0.0 || continue
        liquid_roots = _eta_roots(liquid_ctx, pressure, liquid_spins)
        isempty(liquid_roots) && continue
        rhoL = last(liquid_roots)/liquid_ctx.keta
        liquid = _point(rhoL*NUMBER_PER_MOLAR, T, x, mm, ss, ee, kk)
        liquid === nothing && continue
        ideal_y = _normalized_logs([log(x[i])+liquid.lnphi[i] for i in 1:2])
        candidates = (y0, ideal_y,
                      _fractions(log(y0[1])-log(y0[2])+2.0),
                      _fractions(log(y0[1])-log(y0[2])-2.0))
        for y in candidates
            vapor_ctx = _context(T, y, mm, ss, ee, kk)
            vapor_roots = _eta_roots(vapor_ctx, pressure, _spinodals(vapor_ctx))
            isempty(vapor_roots) && continue
            rhoV = first(vapor_roots)/vapor_ctx.keta
            rhoL > rhoV*(1.0+1.0e-6) || continue
            result = _bubble_newton(T, x, mm, ss, ee, kk, rhoL, rhoV, y,
                                    liquid_ctx, liquid_spins)
            result !== nothing && return result
        end
    end
    _failed_bubble("no distinct stable liquid/vapor solution found; the temperature may be outside the coexistence region")
end

end