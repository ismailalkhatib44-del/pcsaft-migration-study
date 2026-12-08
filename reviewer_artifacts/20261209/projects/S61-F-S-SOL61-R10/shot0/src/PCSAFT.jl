module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY = AVOGADRO * 1.0e-30
const ETA_MAX = 0.74048

# Gross and Sadowski (2001), Table 1; columns indexed by power 0:6.
const A = (
    (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
     97.759208784, -159.59154087, 91.297774084),
    (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
     -65.255885330, 83.318680481, -33.746922930),
    (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
     -4.1302112531, 13.776631870, -8.6728470368)
)
const B = (
    (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
     26.855641363, 206.55133841, -355.60235612),
    (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
     192.67226447, -161.82646165, -165.20769346),
    (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
     -38.804430052, 93.626774077, -29.666905585)
)

# Small forward-mode differentiation type. No numerical differences are used
# for Helmholtz temperature or composition derivatives.
struct _D
    v::Float64
    d::Vector{Float64}
end

Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d .+ b.d)
Base.:+(a::_D, b::Real) = _D(a.v + b, copy(a.d))
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, .-a.d)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d .- b.d)
Base.:-(a::_D, b::Real) = _D(a.v - b, copy(a.d))
Base.:-(a::Real, b::_D) = _D(a - b.v, .-b.d)
Base.:*(a::_D, b::_D) = _D(a.v*b.v, b.v .* a.d .+ a.v .* b.d)
Base.:*(a::_D, b::Real) = _D(a.v*b, a.d .* b)
Base.:*(a::Real, b::_D) = b * a
Base.:/(a::_D, b::_D) =
    _D(a.v/b.v, (a.d .- (a.v/b.v) .* b.d) ./ b.v)
Base.:/(a::_D, b::Real) = _D(a.v/b, a.d ./ b)
Base.:/(a::Real, b::_D) = _D(a/b.v, (-a/b.v^2) .* b.d)
function Base.:^(a::_D, n::Integer)
    n == 0 && return _D(1.0, zeros(length(a.d)))
    n == 1 && return a
    return _D(a.v^n, (n*a.v^(n-1)) .* a.d)
end
Base.exp(a::_D) = _D(exp(a.v), exp(a.v) .* a.d)
Base.log(a::_D) = _D(log(a.v), a.d ./ a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d ./ (1.0+a.v))

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, n, name; positive=false)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    length(value) == n || throw(DimensionMismatch("$name must have length $n"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    v = Float64.(value)
    all(isfinite, v) || throw(ArgumentError("$name must be finite"))
    if positive
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name entries must be positive"))
    end
    return v
end

function _make_model(m, sigma, epsilon, kij)
    n = length(m)
    p1 = zeros(n, n)
    p2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j])/2.0
        eij = sqrt(epsilon[i])*sqrt(epsilon[j])*(1.0-kij[i,j])
        common = m[i]*m[j]*sij^3
        p1[i,j] = common*eij
        p2[i,j] = common*eij^2
    end
    return _Model(m, sigma, epsilon, kij, p1, p2)
end

function _parameters(x, m, sigma, epsilon, kij)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    xx = _vector(x, n, "x")
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions cannot be negative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx-1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    mm = _vector(m, n, "m"; positive=true)
    ss = _vector(sigma, n, "sigma_A"; positive=true)
    ee = _vector(epsilon, n, "epsilon_K"; positive=true)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i,i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i,i] = 0.0
        for j in (i+1):n
            abs(kk[i,j]-kk[j,i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i,j]+kk[j,i])/2.0
            kk[i,j] = v
            kk[j,i] = v
        end
    end
    return xx, _make_model(mm, ss, ee, kk)
end

function _single(p::_Model, i)
    return _make_model([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1,1))
end

function _scale(T, x, p)
    q3 = 0.0
    for i in eachindex(x)
        d = p.sigma[i]*(1.0-0.12*exp(-3.0*p.epsilon[i]/T))
        q3 += x[i]*p.m[i]*d^3
    end
    return (pi/6.0)*NUMBER_DENSITY*q3
end

function _coefficient(table, j, mb)
    f = (mb-1.0)/mb
    return table[1][j] + f*table[2][j] +
           f*((mb-2.0)/mb)*table[3][j]
end

# All scalar arguments may be Float64 or _D. The extension away from sum(x)=1
# is intentional: chemical potentials require unconstrained x derivatives.
function _core(T, rho, x, p::_Model)
    n = length(x)
    seed = T*0.0 + rho*0.0 + x[1]*0.0
    d = [p.sigma[i]*(1.0-0.12*exp(-3.0*p.epsilon[i]/T)) for i in 1:n]
    q0 = seed
    q1 = seed
    q2 = seed
    q3 = seed
    for i in 1:n
        w = x[i]*p.m[i]
        q0 += w
        q1 += w*d[i]
        q2 += w*d[i]^2
        q3 += w*d[i]^3
    end
    mb = q0
    rn = NUMBER_DENSITY*rho
    eta = (pi/6.0)*rn*q3
    u = 1.0-eta
    z2 = eta*q2/q3
    r12 = q1*q2/(q0*q3)
    r23 = q2^3/(q0*q3^2)

    # Algebraically equivalent to A.6, avoiding divisions by density.
    ahs = 3.0*r12*eta/u + r23*eta/u^2 +
          (r23-1.0)*log1p(-eta)
    zhs = eta/u + 3.0*r12*eta/u^2 +
          r23*eta^2*(3.0-eta)/u^3

    ahc = mb*ahs
    zhc = mb*zhs
    for i in 1:n
        h = d[i]/2.0
        gm1 = eta/u + h*3.0*z2/u^2 + h^2*2.0*z2^2/u^3
        g = 1.0+gm1
        rhodg = eta/u^2 +
                h*(3.0*z2/u^2 + 6.0*z2*eta/u^3) +
                h^2*(4.0*z2^2/u^3 + 6.0*z2^2*eta/u^4)
        weight = x[i]*(p.m[i]-1.0)
        ahc -= weight*log1p(gm1)
        zhc -= weight*rhodg/g
    end

    I1 = seed
    I2 = seed
    D1 = seed
    D2 = seed
    power = seed+1.0
    for j in 1:7
        aj = _coefficient(A, j, mb)
        bj = _coefficient(B, j, mb)
        I1 += aj*power
        I2 += bj*power
        D1 += j*aj*power
        D2 += j*bj*power
        power *= eta
    end

    f = (8.0*eta-2.0*eta^2)/u^4
    g = (20.0*eta-27.0*eta^2+12.0*eta^3-2.0*eta^4) /
        (u^2*(2.0-eta)^2)
    C1 = 1.0/(1.0+mb*f+(1.0-mb)*g)
    fp = (8.0+20.0*eta-4.0*eta^2)/u^5
    gp = (40.0-48.0*eta+12.0*eta^2+2.0*eta^3) /
         (u^3*(2.0-eta)^3)
    C2 = -C1^2*(mb*fp+(1.0-mb)*gp)

    S1 = seed
    S2 = seed
    for i in 1:n, j in 1:n
        S1 += x[i]*x[j]*p.pair1[i,j]/T
        S2 += x[i]*x[j]*p.pair2[i,j]/T^2
    end
    adisp = -2.0*pi*rn*I1*S1 - pi*rn*mb*C1*I2*S2
    zdisp = -2.0*pi*rn*D1*S1 -
            pi*rn*mb*(C1*D2+C2*eta*I2)*S2
    return (a=ahc+adisp, Z=1.0+zhc+zdisp, eta=eta)
end

function _pressure_eta(T, eta, x, p, scale)
    rho = eta/scale
    c = _core(T, rho, x, p)
    return rho*R*T*c.Z
end

function _curve(T, eta, x, p, scale)
    rho = eta/scale
    c = _core(T, _D(rho, [1.0]), x, p)
    pressure = rho*R*T*c.Z.v
    slope = (R*T/scale)*(c.Z.v+rho*c.Z.d[1])
    return pressure, slope
end

function _bisect(f, a, b; rtol=2.0e-13, atol=0.0)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) || return NaN
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) || return NaN
    for iteration in 1:160
        mid = a+(b-a)/2.0
        fm = f(mid)
        isfinite(fm) || return NaN
        fm == 0.0 && return mid
        if b-a <= atol+rtol*max(abs(mid), 1.0e-300)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
            fb = fm
        end
    end
    return a+(b-a)/2.0
end

# Refine sampled extrema of the pressure slope. This also discovers narrow
# pairs of spinodals near a critical point.
function _extreme(f, a, b, direction)
    golden = (sqrt(5.0)-1.0)/2.0
    c = b-golden*(b-a)
    d = a+golden*(b-a)
    fc = direction*f(c)
    fd = direction*f(d)
    for iteration in 1:48
        isfinite(fc) && isfinite(fd) || return (a+b)/2.0
        if fc < fd
            b = d
            d = c
            fd = fc
            c = b-golden*(b-a)
            fc = direction*f(c)
        else
            a = c
            c = d
            fc = fd
            d = a+golden*(b-a)
            fd = direction*f(d)
        end
    end
    return (a+b)/2.0
end

function _deduplicate(values; atol=1.0e-11)
    sort!(values)
    out = Float64[]
    for v in values
        if isempty(out) || abs(v-out[end]) > atol
            push!(out, v)
        end
    end
    return out
end

# Return mechanically stable monotone intervals in packing fraction.
function _branches(T, x, p)
    scale = _scale(T, x, p)
    isfinite(scale) && scale > 0.0 || return NamedTuple[]
    grid = vcat([0.0],
                exp.(range(log(1.0e-14), log(0.02); length=90)),
                collect(range(0.02, ETA_MAX; length=481)))
    grid = _deduplicate(grid; atol=0.0)
    slope(e) = last(_curve(T, e, x, p, scale))
    slopes = [slope(e) for e in grid]
    extra = Float64[]
    for j in 2:(length(grid)-1)
        a, b, c = slopes[j-1], slopes[j], slopes[j+1]
        if isfinite(a) && isfinite(b) && isfinite(c)
            if b < a && b < c
                push!(extra, _extreme(slope, grid[j-1], grid[j+1], 1.0))
            elseif b > a && b > c
                push!(extra, _extreme(slope, grid[j-1], grid[j+1], -1.0))
            end
        end
    end
    nodes = _deduplicate(vcat(grid, extra); atol=0.0)
    vals = [slope(e) for e in nodes]
    spin = Float64[]
    for j in 1:(length(nodes)-1)
        a, b = vals[j], vals[j+1]
        if isfinite(a) && isfinite(b)
            a == 0.0 && push!(spin, nodes[j])
            if signbit(a) != signbit(b)
                root = _bisect(slope, nodes[j], nodes[j+1]; atol=1.0e-14)
                isfinite(root) && push!(spin, root)
            end
        end
    end
    limits = _deduplicate(vcat([0.0], spin, [ETA_MAX]); atol=1.0e-12)
    branches = NamedTuple[]
    for j in 1:(length(limits)-1)
        lo, hi = limits[j], limits[j+1]
        s = slope((lo+hi)/2.0)
        if isfinite(s) && s > 0.0
            pl = _pressure_eta(T, lo, x, p, scale)
            ph = _pressure_eta(T, hi, x, p, scale)
            if isfinite(pl) && isfinite(ph) && ph > pl
                push!(branches, (lo=lo, hi=hi, plo=pl, phi=ph))
            end
        end
    end
    return branches
end

function _roots(T, pressure, x, p, branches)
    scale = _scale(T, x, p)
    roots = Float64[]
    for branch in branches
        if branch.plo <= pressure <= branch.phi
            f(e) = _pressure_eta(T, e, x, p, scale)-pressure
            e = _bisect(f, branch.lo, branch.hi)
            if isfinite(e) && e > 0.0
                push!(roots, e/scale)
            end
        end
    end
    sort!(roots)
    out = Float64[]
    for rho in roots
        if isempty(out) || abs(rho-out[end]) > 1.0e-9*max(rho, out[end])
            push!(out, rho)
        end
    end
    return out
end

function _gibbs(T, rho, pressure, x, p)
    c = _core(T, rho, x, p)
    # Using the imposed pressure improves numerical conditioning at low
    # positive pressures on the liquid branch.
    z = pressure/(rho*R*T)
    return c.a+z-1.0-log(z)
end

function _select_root(T, pressure, x, p, phase)
    branches = _branches(T, x, p)
    roots = _roots(T, pressure, x, p, branches)
    isempty(roots) && return NaN
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    values = [_gibbs(T, rho, pressure, x, p) for rho in roots]
    all(isfinite, values) || return NaN
    return roots[argmin(values)]
end

function _chemical(T, rho, x, p)
    n = length(x)
    xd = [_D(x[i], [i == j ? 1.0 : 0.0 for j in 1:n]) for i in 1:n]
    c = _core(T, rho, xd, p)
    projection = sum(x[i]*c.a.d[i] for i in 1:n)
    mu = [c.a.v+c.Z.v-1.0+c.a.d[i]-projection for i in 1:n]
    return (a=c.a.v, Z=c.Z.v, mu=mu)
end

function _thermo(T, rho, x, p)
    n = length(x)
    td = _D(T, vcat([1.0], zeros(n)))
    xd = [_D(x[i], [j == i+1 ? 1.0 : 0.0 for j in 1:(n+1)])
          for i in 1:n]
    c = _core(td, rho, xd, p)
    a = c.a.v
    z = c.Z.v
    if !isfinite(z) || z <= 0.0
        return nothing
    end
    at = c.a.d[1]
    projection = sum(x[i]*c.a.d[i+1] for i in 1:n)
    lnphi = [a+z-1.0+c.a.d[i+1]-projection-log(z) for i in 1:n]
    ar = R*T*a
    hr = R*T*(-T*at+z-1.0)
    # The supplied public entropy column is the residual at fixed T,V.
    sr = R*(-T*at-a)
    srpt = sr+R*log(z)
    if !all(isfinite, vcat([ar, hr, sr, srpt, z], lnphi))
        return nothing
    end
    return (Z=z, Ares_J_mol=ar, Hres_J_mol=hr,
            Sres_J_mol_K=sr, Sres_PT_J_mol_K=srpt, lnphi=lnphi)
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, lnphi=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous non-associating PC-SAFT at fixed molar density.
Density may be zero. A successful evaluation does not imply phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    eta = rho*_scale(T, xx, p)
    isfinite(eta) && eta <= ETA_MAX ||
        throw(ArgumentError("density exceeds the supported packing fraction"))
    c = _core(T, rho, xx, p)
    pressure = rho*R*T*c.Z
    ar = R*T*c.a
    ok = all(isfinite, (pressure, c.Z, ar))
    return (P_Pa=ok ? pressure : NaN, Z=ok ? c.Z : NaN,
            Ares_J_mol=ok ? ar : NaN, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable density root. `"vapor"` selects the smallest,
`"liquid"` the largest, and `"stable"` the minimum Gibbs-energy root at the
specified composition. Sres_J_mol_K uses the supplied public table's fixed
T,V convention; Sres_PT_J_mol_K gives the fixed T,P convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    pressure = _positive(P_Pa, "P_Pa")
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    masses = _vector(molar_mass_g_mol, length(xx), "molar_mass_g_mol";
                     positive=true)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    rho = _select_root(T, pressure, xx, p, ph)
    isfinite(rho) ||
        return _state_failure(length(xx), "No mechanically stable density root found")
    t = _thermo(T, rho, xx, p)
    t === nothing &&
        return _state_failure(length(xx), "Nonfinite thermodynamic properties")
    calculated = rho*R*T*t.Z
    abs(calculated-pressure) <= 1.0e-6+1.0e-8*pressure ||
        return _state_failure(length(xx), "Density root did not meet pressure tolerance")
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho*sum(xx .* masses)*1.0e-3,
            Z=t.Z, Ares_J_mol=t.Ares_J_mol, Hres_J_mol=t.Hres_J_mol,
            Sres_J_mol_K=t.Sres_J_mol_K,
            Sres_PT_J_mol_K=t.Sres_PT_J_mol_K,
            lnphi=t.lnphi, converged=true)
end

function _saturation(T, p::_Model)
    x = [1.0]
    branches = _branches(T, x, p)
    length(branches) >= 2 || return nothing
    lower = max(first(branches).plo, last(branches).plo, 0.0)
    upper = min(first(branches).phi, last(branches).phi)
    isfinite(upper) && upper > lower && upper > 0.0 || return nothing
    if lower == 0.0
        left = max(upper*1.0e-25, floatmin(Float64)*1.0e20)
    else
        left = lower+1.0e-11*(upper-lower)
    end
    right = upper-1.0e-11*(upper-lower)
    right > left > 0.0 || return nothing
    function delta(logp)
        pressure = exp(logp)
        roots = _roots(T, pressure, x, p, branches)
        length(roots) >= 2 || return NaN
        first(roots)*(1.0+1.0e-7) < last(roots) || return NaN
        return _gibbs(T, last(roots), pressure, x, p) -
               _gibbs(T, first(roots), pressure, x, p)
    end
    previous_q = NaN
    previous_f = NaN
    solution = NaN
    for q in range(log(left), log(right); length=121)
        f = delta(q)
        if isfinite(f)
            if abs(f) < 1.0e-11
                solution = q
                break
            elseif isfinite(previous_f) && signbit(f) != signbit(previous_f)
                solution = _bisect(delta, previous_q, q)
                break
            end
            previous_q = q
            previous_f = f
        else
            previous_q = NaN
            previous_f = NaN
        end
    end
    isfinite(solution) || return nothing
    pressure = exp(solution)
    roots = _roots(T, pressure, x, p, branches)
    length(roots) >= 2 || return nothing
    rl, rv = last(roots), first(roots)
    rl > rv*(1.0+1.0e-6) || return nothing
    abs(delta(solution)) < 1.0e-8 || return nothing
    for rho in (rl, rv)
        c = _core(T, rho, x, p)
        abs(rho*R*T*c.Z-pressure) <= 1.0e-6+1.0e-7*pressure || return nothing
    end
    return (P=pressure, rl=rl, rv=rv)
end

# Logistic composition, evaluated without subtracting a number close to one.
function _vapor(q)
    if q >= 0.0
        e = exp(-q)
        return [1.0/(1.0+e), e/(1.0+e)]
    else
        e = exp(q)
        return [e/(1.0+e), 1.0/(1.0+e)]
    end
end

function _bubble_residual(T, x, p, u, pressure_scale)
    all(isfinite, u) || return nothing
    -690.0 < u[1] < log(ETA_MAX) || return nothing
    -690.0 < u[2] < log(ETA_MAX) || return nothing
    abs(u[3]) < 690.0 || return nothing
    y = _vapor(u[3])
    rl = exp(u[1])/_scale(T, x, p)
    rv = exp(u[2])/_scale(T, y, p)
    isfinite(rl) && isfinite(rv) && rl > rv*(1.0+1.0e-7) || return nothing
    l = _chemical(T, rl, x, p)
    v = _chemical(T, rv, y, p)
    pl = rl*R*T*l.Z
    pv = rv*R*T*v.Z
    logdensity = log(rl)-log(rv)
    f = [(pl-pv)/pressure_scale,
         log(x[1])-log(y[1])+logdensity+l.mu[1]-v.mu[1],
         log(x[2])-log(y[2])+logdensity+l.mu[2]-v.mu[2]]
    all(isfinite, f) || return nothing
    return (f=f, P=(pl+pv)/2.0, pl=pl, pv=pv, y=y, rl=rl, rv=rv)
end

function _verify_bubble(T, x, p, candidate)
    pressure = candidate.P
    isfinite(pressure) && pressure > 0.0 || return nothing
    xlroots = _roots(T, pressure, x, p, _branches(T, x, p))
    y = candidate.y
    yvroots = _roots(T, pressure, y, p, _branches(T, y, p))
    isempty(xlroots) && return nothing
    isempty(yvroots) && return nothing
    rl, rv = last(xlroots), first(yvroots)
    abs(rl-candidate.rl) <= 2.0e-6*rl || return nothing
    abs(rv-candidate.rv) <= 2.0e-6*rv || return nothing
    rl > rv*(1.0+1.0e-6) || return nothing
    l = _chemical(T, rl, x, p)
    v = _chemical(T, rv, y, p)
    l.Z > 0.0 && v.Z > 0.0 || return nothing
    for i in 1:2
        residual = log(x[i])-log(y[i])+l.mu[i]-v.mu[i]-
                   log(l.Z)+log(v.Z)
        abs(residual) <= 2.0e-7 || return nothing
    end
    for (rho, composition) in ((rl, x), (rv, y))
        scale = _scale(T, composition, p)
        calculated, slope = _curve(T, rho*scale, composition, p, scale)
        slope > 0.0 || return nothing
        abs(calculated-pressure) <= 1.0e-6+1.0e-7*pressure || return nothing
    end
    return (P=pressure, y=y/sum(y), rl=rl, rv=rv)
end

# Solve pressure equality and two chemical-potential equalities in log(eta_L),
# log(eta_V), and log(y1/y2). Finite differences are used only for this solver
# Jacobian; each residual contains differentiated Helmholtz chemical potentials.
function _bubble_newton(T, x, p, pressure, rl, rv, q)
    u = [log(rl*_scale(T, x, p)),
         log(rv*_scale(T, _vapor(q), p)), q]
    scale = max(pressure, 1.0)
    current = _bubble_residual(T, x, p, u, scale)
    current === nothing && return nothing
    for iteration in 1:75
        f = current.f
        pressure_error = abs(current.pl-current.pv)
        if maximum(abs.(f)) < 1.0e-9 &&
           pressure_error < 1.0e-6+1.0e-8*max(abs(current.P), 1.0) &&
           current.P > 0.0
            return _verify_bubble(T, x, p, current)
        end
        jacobian = zeros(3,3)
        h = 2.0e-5
        for j in 1:3
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            plus = _bubble_residual(T, x, p, up, scale)
            minus = _bubble_residual(T, x, p, um, scale)
            if plus !== nothing && minus !== nothing
                jacobian[:,j] = (plus.f-minus.f)/(2.0*h)
            elseif plus !== nothing
                jacobian[:,j] = (plus.f-f)/h
            elseif minus !== nothing
                jacobian[:,j] = (f-minus.f)/h
            else
                return nothing
            end
        end
        step = try
            -(jacobian \ f)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        divisor = max(1.0, abs(step[1]), abs(step[2]), abs(step[3])/3.0)
        step ./= divisor
        merit = sum(abs2, f)
        alpha = 1.0
        accepted = false
        for backtrack in 1:25
            trial_u = u+alpha*step
            trial = _bubble_residual(T, x, p, trial_u, scale)
            if trial !== nothing &&
               sum(abs2, trial.f) < (1.0-1.0e-4*alpha)*merit
                u = trial_u
                current = trial
                accepted = true
                break
            end
            alpha /= 2.0
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_result(c)
    return (P_Pa=c.P, y_vapor=c.y,
            rho_liquid_mol_m3=c.rl, rho_vapor_mol_m3=c.rv,
            converged=true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a nontrivial vapor-liquid equilibrium at fixed liquid composition.
Pure fluids and binary endpoints reduce to saturation. Failure to locate
a distinct, mechanically stable phase pair returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(x)
    _vector(molar_mass_g_mol, n, "molar_mass_g_mol"; positive=true)
    if n == 1 || any(t -> t == 0.0, x)
        i = argmax(x)
        sat = _saturation(T, _single(p, i))
        sat === nothing &&
            return _bubble_failure(n, "No distinct pure-fluid coexistence pair found")
        return _bubble_result((P=sat.P, y=copy(x), rl=sat.rl, rv=sat.rv))
    end

    liquid_branches = _branches(T, x, p)
    isempty(liquid_branches) &&
        return _bubble_failure(n, "No liquid density branch found")

    # Pure-fluid saturation supplies initial estimates where it exists.
    # Otherwise use a molecular-scale pressure solely as a starting guess.
    estimates = zeros(2)
    for i in 1:2
        sat = _saturation(T, _single(p, i))
        if sat === nothing
            molecular_volume = NUMBER_DENSITY*p.m[i]*p.sigma[i]^3
            exponent = clamp(-2.0*p.m[i]*(p.epsilon[i]/T-0.5), -100.0, 100.0)
            estimates[i] = 0.1*R*T/molecular_volume*exp(exponent)
        else
            estimates[i] = sat.P
        end
    end
    all(t -> isfinite(t) && t > 0.0, estimates) ||
        return _bubble_failure(n, "Unable to form finite equilibrium starting guesses")
    base = sum(x .* estimates)
    qx = log(x[1])-log(x[2])
    qb = qx+log(estimates[1])-log(estimates[2])
    qb = clamp(qb, -680.0, 680.0)
    guesses = unique([qb, qx, qb-2.0, qb+2.0, qx-3.0, qx+3.0,
                      -6.0, -3.0, 0.0, 3.0, 6.0])
    guesses = [clamp(q, -680.0, 680.0) for q in guesses]
    vapor_cache = [(q=q, y=_vapor(q), branches=_branches(T, _vapor(q), p))
                   for q in guesses]
    pressures = [base*f for f in
                 (1.0, 0.5, 2.0, 0.2, 5.0, 0.05, 20.0,
                  0.01, 100.0, 0.001, 1000.0, 0.0001)]
    liquid_minimum = last(liquid_branches).plo
    if liquid_minimum > 0.0
        pushfirst!(pressures, liquid_minimum*1.05)
        push!(pressures, liquid_minimum*1.5)
    end
    for pressure in pressures
        isfinite(pressure) && pressure > 0.0 || continue
        liquid_roots = _roots(T, pressure, x, p, liquid_branches)
        isempty(liquid_roots) && continue
        rl = last(liquid_roots)
        for cache in vapor_cache
            vapor_roots = _roots(T, pressure, cache.y, p, cache.branches)
            isempty(vapor_roots) && continue
            rv = first(vapor_roots)
            rl > rv*(1.0+1.0e-6) || continue
            result = _bubble_newton(T, x, p, pressure, rl, rv, cache.q)
            result === nothing || return _bubble_result(result)
        end
    end
    return _bubble_failure(n, "No verified nontrivial vapor-liquid solution found")
end

end