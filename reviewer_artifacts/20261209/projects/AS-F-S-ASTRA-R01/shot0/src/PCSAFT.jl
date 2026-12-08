module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1e-10)

# Table 1, Gross and Sadowski (2001): rows correspond to powers 0:6.
const AC = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)

const BC = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# A scalar second-order forward differentiation number.
# d and h are actual first and second derivatives, not Taylor coefficients.
struct Jet <: Number
    v::Float64
    d::Float64
    h::Float64
end

Jet(v::Real, d::Real=0.0, h::Real=0.0) =
    Jet(Float64(v), Float64(d), Float64(h))

Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v+b.v, a.d+b.d, a.h+b.h)
Base.:+(a::Jet, b::Real) = Jet(a.v+b, a.d, a.h)
Base.:+(a::Real, b::Jet) = b+a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.h)
Base.:-(a::Jet, b::Jet) = a+(-b)
Base.:-(a::Jet, b::Real) = Jet(a.v-b, a.d, a.h)
Base.:-(a::Real, b::Jet) = Jet(a-b.v, -b.d, -b.h)

Base.:*(a::Jet, b::Jet) =
    Jet(a.v*b.v, a.d*b.v+a.v*b.d,
        a.h*b.v+2*a.d*b.d+a.v*b.h)
Base.:*(a::Jet, b::Real) = Jet(a.v*b, a.d*b, a.h*b)
Base.:*(a::Real, b::Jet) = b*a

Base.inv(a::Jet) =
    Jet(inv(a.v), -a.d/a.v^2, 2*a.d^2/a.v^3-a.h/a.v^2)
Base.:/(a::Jet, b::Jet) = a*inv(b)
Base.:/(a::Jet, b::Real) = Jet(a.v/b, a.d/b, a.h/b)
Base.:/(a::Real, b::Jet) = a*inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return Jet(a.v^n, n*a.v^(n-1)*a.d,
               n*a.v^(n-1)*a.h+n*(n-1)*a.v^(n-2)*a.d^2)
end

function Base.exp(a::Jet)
    ev = exp(a.v)
    return Jet(ev, ev*a.d, ev*(a.h+a.d^2))
end

Base.log(a::Jet) =
    Jet(log(a.v), a.d/a.v, a.h/a.v-a.d^2/a.v^2)

function Base.log1p(a::Jet)
    u = 1+a.v
    return Jet(log1p(a.v), a.d/u, a.h/u-a.d^2/u^2)
end

_value(a::Real) = Float64(a)
_value(a::Jet) = a.v

function _positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    y = Float64(v)
    isfinite(y) && y > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return y
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(v)
    all(isfinite, w) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return w
end

function _positive_vector(v, name, n=nothing)
    w = _vector(v, name)
    n === nothing || length(w) == n ||
        throw(ArgumentError("$name has an incompatible length"))
    all(t -> t > 0, w) ||
        throw(ArgumentError("$name entries must be positive"))
    return w
end

function _composition(x, n)
    z = _vector(x, "composition")
    length(z) == n ||
        throw(ArgumentError("composition has an incompatible length"))
    all(t -> t >= 0, z) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    total = sum(z)
    total > 0 && abs(total-1) <= 1e-8 ||
        throw(ArgumentError("composition must sum to one within 1e-8"))
    return z ./ total
end

function _input(T, x, m, sigma, epsilon, kij)
    temperature = _positive_scalar(T, "temperature")
    mm = _positive_vector(m, "m")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    ss = _positive_vector(sigma, "sigma_A", n)
    ee = _positive_vector(epsilon, "epsilon_K", n)
    xx = _composition(x, n)
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk-transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i, i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))
    kk = (kk+transpose(kk))/2
    for i in 1:n
        kk[i, i] = 0.0
    end

    q1 = zeros(n, n)
    q2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = (ss[i]+ss[j])/2
        eij = sqrt(ee[i])*sqrt(ee[j])*(1-kk[i, j])
        prefactor = mm[i]*mm[j]*sij^3
        q1[i, j] = prefactor*eij
        q2[i, j] = prefactor*eij^2
    end
    all(isfinite, q1) && all(isfinite, q2) ||
        throw(ArgumentError("parameters overflow Float64 pair calculations"))
    p = (m=mm, sigma=ss, epsilon=ee, kij=kk, q1=q1, q2=q2)
    return temperature, xx, p
end

function _subset(p, indices)
    return (
        m=p.m[indices],
        sigma=p.sigma[indices],
        epsilon=p.epsilon[indices],
        kij=p.kij[indices, indices],
        q1=p.q1[indices, indices],
        q2=p.q2[indices, indices],
    )
end

# This function deliberately does not normalize x: unconstrained composition
# derivatives are required in the chemical-potential identity, A.33.
function _prepare(T, x, p)
    n = length(x)
    d = [p.sigma[i]*(1-0.12*exp(-3*p.epsilon[i]/T)) for i in 1:n]
    s0 = sum(x[i]*p.m[i] for i in 1:n)
    s1 = sum(x[i]*p.m[i]*d[i] for i in 1:n)
    s2 = sum(x[i]*p.m[i]*d[i]^2 for i in 1:n)
    s3 = sum(x[i]*p.m[i]*d[i]^3 for i in 1:n)
    f1 = (s0-1)/s0
    f2 = f1*(s0-2)/s0
    ac = [row[1]+f1*row[2]+f2*row[3] for row in AC]
    bc = [row[1]+f1*row[2]+f2*row[3] for row in BC]

    mix1 = sum(x[i]*x[j]*p.q1[i, j] for i in 1:n, j in 1:n)/T
    mix2 = sum(x[i]*x[j]*p.q2[i, j] for i in 1:n, j in 1:n)/T^2
    ratio = s2/s3

    return (
        mbar=s0,
        c=(pi/6)*NA*1e-30*s3,
        hs1=3*s1*s2/(s0*s3),
        hs2=s2^3/(s0*s3^2),
        g1=[1.5*d[i]*ratio for i in 1:n],
        g2=[0.5*d[i]^2*ratio^2 for i in 1:n],
        weights=[x[i]*(p.m[i]-1) for i in 1:n],
        ac=ac,
        bc=bc,
        disp1=12*mix1/s3,
        disp2=6*s0*mix2/s3,
    )
end

function _poly(coefficients, x)
    a = coefficients[end]
    for i in (length(coefficients)-1):-1:1
        a = a*x+coefficients[i]
    end
    return a
end

# Reduced residual molar Helmholtz energy, a = Ares/(RT).
# A.6 is algebraically rearranged using density-independent moment ratios.
# This removes divisions by density and remains regular at eta = 0.
function _a(c, eta)
    u = 1-eta
    hs = c.hs1*eta/u+c.hs2*eta/u^2+(c.hs2-1)*log1p(-eta)
    hc = c.mbar*hs
    for i in eachindex(c.weights)
        gm1 = eta/u+c.g1[i]*eta/u^2+c.g2[i]*eta^2/u^3
        hc -= c.weights[i]*log1p(gm1)
    end
    compression = 1+c.mbar*(8*eta-2*eta^2)/u^4+
        (1-c.mbar)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/
        (u*(2-eta))^2
    i1 = _poly(c.ac, eta)
    i2 = _poly(c.bc, eta)
    return hc-c.disp1*eta*i1-c.disp2*eta*i2/compression
end

function _fixed(c, eta::Real)
    a = _a(c, Jet(eta, 1.0))
    z = 1+eta*a.d
    return (
        a=a.v,
        Z=z,
        q=eta*z,
        slope=1+2*eta*a.d+eta^2*a.h,
    )
end

function _chemical(T, rho, x, p, c=_prepare(T, x, p))
    eta = rho*c.c
    st = _fixed(c, eta)
    n = length(x)
    if n == 1
        mu = [st.a+st.Z-1]
    else
        ax = zeros(n)
        for k in 1:n
            xj = [Jet(x[i], i == k ? 1.0 : 0.0) for i in 1:n]
            cj = _prepare(T, xj, p)
            ax[k] = _a(cj, rho*cj.c).d
        end
        weighted = sum(x[i]*ax[i] for i in 1:n)
        mu = [st.a+st.Z-1+ax[i]-weighted for i in 1:n]
    end
    return (mu=mu, st=st, rho=rho, eta=eta)
end

function _bisect(f, lo, hi)
    fl = f(lo)
    fh = f(hi)
    fl == 0 && return lo
    fh == 0 && return hi
    signbit(fl) != signbit(fh) ||
        throw(ArgumentError("internal root bracket has no sign change"))
    for iteration in 1:90
        mid = (lo+hi)/2
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || error("nonfinite value while locating a spinodal")
        fm == 0 && return mid
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    return (lo+hi)/2
end

function _golden_min(f, lo, hi)
    ratio = (sqrt(5.0)-1)/2
    a = hi-ratio*(hi-lo)
    b = lo+ratio*(hi-lo)
    fa, fb = f(a), f(b)
    for iteration in 1:55
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi-ratio*(hi-lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo+ratio*(hi-lo)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

# Locate positive-slope intervals of the isotherm q(eta)=eta*Z.
# Local extremum refinement can find a narrow near-critical loop even when
# both spinodals fall between adjacent ordinary grid points.
function _topology(c)
    grid = vcat(
        [0.0],
        exp.(range(log(1e-12), log(0.025), length=85)),
        collect(range(0.0001, ETA_MAX, length=513)),
    )
    sort!(grid)
    unique!(grid)
    slopes = [_fixed(c, e).slope for e in grid]
    all(isfinite, slopes) ||
        error("nonfinite density derivatives for the supplied parameters")
    slope(e) = _fixed(c, e).slope
    spins = Float64[]

    for i in 1:(length(grid)-1)
        slopes[i] == 0 && push!(spins, grid[i])
        if signbit(slopes[i]) != signbit(slopes[i+1])
            push!(spins, _bisect(slope, grid[i], grid[i+1]))
        end
    end

    for i in 2:(length(grid)-1)
        di = slopes[i]
        ismin = di >= 0 && di < slopes[i-1] && di < slopes[i+1]
        ismax = di <= 0 && di > slopes[i-1] && di > slopes[i+1]
        if ismin || ismax
            sense = ismin ? 1.0 : -1.0
            e = _golden_min(t -> sense*slope(t), grid[i-1], grid[i+1])
            de = slope(e)
            if signbit(slopes[i-1]) != signbit(de)
                push!(spins, _bisect(slope, grid[i-1], e))
            end
            if signbit(de) != signbit(slopes[i+1])
                push!(spins, _bisect(slope, e, grid[i+1]))
            end
        end
    end

    sort!(spins)
    distinct = Float64[]
    for s in spins
        if 0 < s < ETA_MAX &&
           (isempty(distinct) || s-distinct[end] > 5e-12)
            push!(distinct, s)
        end
    end

    edges = vcat([0.0], distinct, [ETA_MAX])
    segments = NTuple{4, Float64}[]
    for i in 1:(length(edges)-1)
        lo, hi = edges[i], edges[i+1]
        if slope((lo+hi)/2) > 0
            qlo, qhi = _fixed(c, lo).q, _fixed(c, hi).q
            if isfinite(qlo) && isfinite(qhi) && qhi > qlo
                push!(segments, (lo, hi, qlo, qhi))
            end
        end
    end
    return segments
end

function _root_segment(c, target, segment)
    lo, hi, qlo, qhi = segment
    qlo <= target <= qhi ||
        throw(ArgumentError("pressure lies outside the root interval"))
    target == qlo && return lo
    target == qhi && return hi
    e = lo == 0 ? clamp(target, lo, hi) : (lo+hi)/2

    for iteration in 1:120
        st = _fixed(c, e)
        f = st.q-target
        abs(f) <= 5e-14*max(abs(target), 1e-300) && return e
        if f > 0
            hi = e
        else
            lo = e
        end
        hi-lo <= 4*eps(max(abs(lo), abs(hi), 1e-8)) && break
        trial = e-f/st.slope
        if !isfinite(trial) || !(lo < trial < hi)
            trial = (lo+hi)/2
        end
        trial == e && break
        e = trial
    end

    choices = [lo, e, hi]
    errors = [abs(_fixed(c, t).q-target) for t in choices]
    return choices[argmin(errors)]
end

function _roots(c, target, segments=_topology(c))
    roots = Float64[]
    for segment in segments
        if segment[3] <= target <= segment[4]
            e = _root_segment(c, target, segment)
            if e > 0 && (isempty(roots) || abs(e-roots[end]) > 5e-12)
                push!(roots, e)
            end
        end
    end
    return roots
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Ures_J_mol=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), converged=false, message=message,
        pressure_residual_Pa=NaN, root_count=0,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous pressure and residual Helmholtz energy at fixed molar
density. Zero density returns the exact ideal-gas limit. Negative density
and packing fractions at or above the close-packing limit are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _input(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _prepare(T, xx, p)
    eta = rho*c.c
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the fluid domain"))
    st = _fixed(c, eta)
    pressure = rho*R*T*st.Z
    energy = R*T*st.a
    ok = all(isfinite, (pressure, st.Z, energy, st.slope))
    return (
        P_Pa=pressure, Z=st.Z, Ares_J_mol=energy,
        converged=ok, eta=eta, dP_drho_J_mol=R*T*st.slope,
        mechanically_stable=st.slope >= 0,
        message=ok ? "evaluated" : "nonfinite EOS result",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root. "vapor" selects the
lowest root, "liquid" the highest, and "stable" the lowest molar Gibbs energy.
With one root all three selectors identify that root.

Sres_J_mol_K is the residual entropy relative to an ideal gas at the same
T and density, matching the supplied public table. Sres_TP_J_mol_K is the
alternative residual entropy at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _input(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive_scalar(P_Pa, "pressure")
    masses = _positive_vector(molar_mass_g_mol, "molar_mass_g_mol", length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selector = String(phase)
    selector in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _prepare(T, xx, p)
    target = pressure*c.c/(R*T)
    roots = _roots(c, target)
    filter!(e -> begin
        st = _fixed(c, e)
        isfinite(st.a) && isfinite(st.Z) && st.Z > 0
    end, roots)
    isempty(roots) &&
        return _state_failure(length(xx), "no admissible stable density root")

    chosen = if selector == "vapor"
        first(roots)
    elseif selector == "liquid"
        last(roots)
    else
        gibbs = [begin
            st = _fixed(c, e)
            st.a+st.Z-1-log(st.Z)
        end for e in roots]
        roots[argmin(gibbs)]
    end

    rho = chosen/c.c
    chem = _chemical(T, rho, xx, p, c)
    st = chem.st
    tc = _prepare(Jet(T, 1.0), xx, p)
    aT = _a(tc, rho*tc.c).d

    A = R*T*st.a
    U = -R*T^2*aT
    H = U+R*T*(st.Z-1)
    SV = R*(-T*aT-st.a)
    SP = SV+R*log(st.Z)
    G = R*T*(st.a+st.Z-1-log(st.Z))
    lnphi = chem.mu .- log(st.Z)
    residual = rho*R*T*st.Z-pressure
    ok = all(isfinite, (rho, st.Z, A, U, H, SV, SP, G)) &&
         all(isfinite, lnphi) &&
         st.slope >= -1e-10 &&
         abs(residual) <= max(2e-5, pressure*2e-8)

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho*sum(xx .* masses)/1000,
        Z=st.Z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=SV,
        Sres_TP_J_mol_K=SP,
        Ures_J_mol=U,
        Gres_J_mol=G,
        lnphi=lnphi,
        converged=ok,
        message=ok ? "converged" : "density or property verification failed",
        pressure_residual_Pa=residual,
        root_count=length(roots),
        eta=chosen,
        dP_drho_J_mol=R*T*st.slope,
    )
end

# Pure saturation is used for endpoint bubble calculations and for numerical
# initialization. No component-specific correlations or lookup tables occur.
function _saturation(T, p)
    c = _prepare(T, [1.0], p)
    segments = _topology(c)
    length(segments) >= 2 || return nothing
    vapor, liquid = first(segments), last(segments)
    lower = max(0.0, vapor[3], liquid[3])
    upper = min(vapor[4], liquid[4])
    upper > lower && upper > 0 || return nothing
    width = upper-lower
    qlo = lower > 0 ? lower+width*1e-9 : max(upper*1e-25, 1e-100)
    qhi = upper-width*1e-9
    0 < qlo < qhi || return nothing

    function difference(q)
        ev = _root_segment(c, q, vapor)
        el = _root_segment(c, q, liquid)
        sv, sl = _fixed(c, ev), _fixed(c, el)
        # log(rho_l/rho_v)+mu_l^res-mu_v^res, without log(Z).
        f = log(el/ev)+sl.a+sl.Z-sv.a-sv.Z
        return f, el, ev
    end

    fl = difference(qlo)[1]
    fh = difference(qhi)[1]
    isfinite(fl) && isfinite(fh) || return nothing
    signbit(fl) != signbit(fh) || return nothing
    lo, hi = log(qlo), log(qhi)
    q = sqrt(qlo)*sqrt(qhi)
    f, el, ev = difference(q)
    iterations = 0

    for iteration in 1:110
        iterations = iteration
        q = exp((lo+hi)/2)
        f, el, ev = difference(q)
        if abs(f) < 2e-12 || hi-lo < 2e-13
            break
        end
        if signbit(f) == signbit(fl)
            lo, fl = log(q), f
        else
            hi, fh = log(q), f
        end
    end

    sl, sv = _fixed(c, el), _fixed(c, ev)
    pressure = q*R*T/c.c
    pl, pv = sl.q*R*T/c.c, sv.q*R*T/c.c
    if !(abs(f) < 2e-8 && pressure > 0 && sl.Z > 0 && sv.Z > 0 &&
         sl.slope > 0 && sv.slope > 0 && el > ev*(1+1e-7) &&
         abs(pl-pv) <= max(2e-5, pressure*2e-7))
        return nothing
    end
    return (
        P=pressure, el=el, ev=ev, rhol=el/c.c, rhov=ev/c.c,
        iterations=iterations,
    )
end

function _fractions(u)
    if u >= 0
        w = exp(-u)
        return [1/(1+w), w/(1+w)]
    else
        w = exp(u)
        return [w/(1+w), 1/(1+w)]
    end
end

_eta(u) = ETA_MAX*_fractions(u)[1]
_inveta(e) = log(e/(ETA_MAX-e))

function _bubble_residual(u, T, x, p, cl)
    el, ev = _eta(u[1]), _eta(u[2])
    y = _fractions(u[3])
    cv = _prepare(T, y, p)
    rhol, rhov = el/cl.c, ev/cv.c
    l = _chemical(T, rhol, x, p, cl)
    v = _chemical(T, rhov, y, p, cv)
    fp = (rhol*l.st.Z-rhov*v.st.Z)/sqrt(rhol*rhov)
    logratio = log(rhol)-log(rhov)
    f = [
        fp,
        log(x[1])-log(y[1])+logratio+l.mu[1]-v.mu[1],
        log(x[2])-log(y[2])+logratio+l.mu[2]-v.mu[2],
    ]
    return (f=f, liquid=l, vapor=v, y=y, cv=cv)
end

function _bubble_candidate(b, T, iterations)
    l, v = b.liquid, b.vapor
    pl, pv = R*T*l.rho*l.st.Z, R*T*v.rho*v.st.Z
    pressure = (pl+pv)/2
    if !(all(isfinite, b.f) && isfinite(pressure) && pressure > 0 &&
         l.st.Z > 0 && v.st.Z > 0 &&
         l.st.slope > 0 && v.st.slope > 0 &&
         l.eta-v.eta > 1e-6*max(l.eta, v.eta, 0.01) &&
         abs(pl-pv) <= max(2e-5, 2e-7*pressure) &&
         max(abs(b.f[2]), abs(b.f[3])) < 2e-8)
        return nothing
    end
    return (
        P_Pa=pressure,
        y_vapor=copy(b.y),
        rho_liquid_mol_m3=l.rho,
        rho_vapor_mol_m3=v.rho,
        converged=true,
        message="pressure and component fugacities converged",
        pressure_residual_Pa=pl-pv,
        fugacity_log_residual=copy(b.f[2:3]),
        iterations=iterations,
    )
end

function _newton_bubble(seed, T, x, p, cl)
    u = copy(seed)
    for iteration in 1:100
        b = _bubble_residual(u, T, x, p, cl)
        f = b.f
        all(isfinite, f) || return nothing

        if maximum(abs.(f)) < 1e-6
            candidate = _bubble_candidate(b, T, iteration)
            candidate === nothing || return candidate
        end

        jac = zeros(3, 3)
        step_size = 5e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += step_size
            um[j] -= step_size
            fp = _bubble_residual(up, T, x, p, cl).f
            fm = _bubble_residual(um, T, x, p, cl).f
            jac[:, j] = (fp-fm)/(2*step_size)
        end
        all(isfinite, jac) || return nothing
        merit = sum(abs2, f)
        isfinite(merit) || return nothing
        accepted = false

        # Newton first; regularized least-squares steps are fallback directions.
        for damping in (0.0, 1e-8, 1e-5, 1e-2, 1.0)
            step = try
                if damping == 0
                    -(jac \ f)
                else
                    hessian = transpose(jac)*jac
                    for j in 1:3
                        hessian[j, j] += damping*(1+hessian[j, j])
                    end
                    -(hessian \ (transpose(jac)*f))
                end
            catch err
                if err isa SingularException || err isa LAPACKException
                    continue
                end
                rethrow()
            end
            all(isfinite, step) || continue
            maxstep = maximum(abs.(step))
            maxstep > 2.5 && (step .*= 2.5/maxstep)

            alpha = 1.0
            for line_iteration in 1:16
                trial = u+alpha*step
                admissible = -650 < trial[1] < 28 &&
                             -650 < trial[2] < 28 &&
                             -700 < trial[3] < 700 &&
                             _eta(trial[1]) > _eta(trial[2])*(1+1e-7)
                if admissible
                    bt = _bubble_residual(trial, T, x, p, cl)
                    if all(isfinite, bt.f) &&
                       sum(abs2, bt.f) < merit*(1-1e-4*alpha)
                        u = trial
                        accepted = true
                        break
                    end
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
        pressure_residual_Pa=NaN,
        fugacity_log_residual=fill(NaN, 2),
        iterations=0,
    )
end

function _outer_branches(candidate, T, x, p, cl, liquid_segments)
    pressure = candidate.P_Pa
    yl = candidate.y_vapor
    cv = _prepare(T, yl, p)
    liquid_roots = _roots(cl, pressure*cl.c/(R*T), liquid_segments)
    vapor_roots = _roots(cv, pressure*cv.c/(R*T))
    isempty(liquid_roots) && return false
    isempty(vapor_roots) && return false
    el = candidate.rho_liquid_mol_m3*cl.c
    ev = candidate.rho_vapor_mol_m3*cv.c
    return abs(el-last(liquid_roots)) <= 1e-5*max(el, 1e-5) &&
           abs(ev-first(vapor_roots)) <= 1e-5*max(ev, 1e-5)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid bubble point. Solves pressure equality and
both component chemical-potential equalities using bounded density and
composition coordinates. Exact composition endpoints use pure saturation.
Returns converged=false if no verified coexistence solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _input(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _positive_vector(molar_mass_g_mol, "molar_mass_g_mol", 2)

    if any(t -> t == 0, x)
        active = x[1] > 0 ? 1 : 2
        sat = _saturation(T, _subset(p, [active]))
        sat === nothing &&
            return _bubble_failure("no resolved subcritical pure saturation")
        return (
            P_Pa=sat.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rhol,
            rho_vapor_mol_m3=sat.rhov,
            converged=true,
            message="pure-component saturation endpoint",
            pressure_residual_Pa=0.0,
            fugacity_log_residual=[0.0, 0.0],
            iterations=sat.iterations,
        )
    end

    cl = _prepare(T, x, p)
    liquid_segments = _topology(cl)
    isempty(liquid_segments) &&
        return _bubble_failure("no mechanically stable liquid search interval")

    saturations = [_saturation(T, _subset(p, [i])) for i in 1:2]
    pstar = zeros(2)
    for i in 1:2
        if saturations[i] === nothing
            ci = _prepare(T, [1.0], _subset(p, [i]))
            # A dimensional initial guess only, not an added EOS correlation.
            pstar[i] = 0.03*R*T/ci.c
        else
            pstar[i] = saturations[i].P
        end
    end
    pref = sum(x .* pstar)
    isfinite(pref) && pref > 0 ||
        return _bubble_failure("unable to construct finite initial guesses")
    logy0 = log(x[1])+log(pstar[1])-log(x[2])-log(pstar[2])
    logy0 = clamp(logy0, -600.0, 600.0)

    liquid_guesses = Float64[]
    for pressure in (pref, pref/4, 4*pref)
        roots = _roots(cl, pressure*cl.c/(R*T), liquid_segments)
        if !isempty(roots) && last(roots) > 0.06
            push!(liquid_guesses, last(roots))
        end
    end
    if all(s -> s !== nothing, saturations)
        push!(liquid_guesses, sum(x[i]*saturations[i].el for i in 1:2))
    end
    zero_roots = _roots(cl, 1e-12, liquid_segments)
    if !isempty(zero_roots) && last(zero_roots) > 0.06
        push!(liquid_guesses, last(zero_roots))
    end
    if length(liquid_segments) > 1
        lo = last(liquid_segments)[1]
        push!(liquid_guesses, lo+0.1*(ETA_MAX-lo))
    end
    append!(liquid_guesses, [0.35, 0.45, 0.25, 0.55])
    filter!(e -> isfinite(e) && 0.015 < e < 0.70, liquid_guesses)
    distinct = Float64[]
    for e in liquid_guesses
        all(v -> abs(v-e) > 1e-5, distinct) && push!(distinct, e)
    end

    seeds = Vector{Float64}[]
    for el in distinct
        # Raoult-like guesses use EOS pure saturation whenever it exists.
        for shift in (0.0, -2.0, 2.0)
            logy = clamp(logy0+shift, -600.0, 600.0)
            y = _fractions(logy)
            cv = _prepare(T, y, p)
            ev = clamp(pref*cv.c/(R*T), 1e-14, min(0.18, 0.65*el))
            push!(seeds, [_inveta(el), _inveta(ev), logy])
        end

        # A separate seed equates liquid chemical potentials to an ideal
        # dilute vapor; this remains useful with a supercritical constituent.
        l = _chemical(T, el/cl.c, x, p, cl)
        logs = [log(x[i])+log(l.rho)+l.mu[i] for i in 1:2]
        if all(isfinite, logs)
            logy = clamp(logs[1]-logs[2], -600.0, 600.0)
            y = _fractions(logy)
            cv = _prepare(T, y, p)
            largest = maximum(logs)
            logrho = largest+log(sum(exp(t-largest) for t in logs))
            logev = clamp(logrho+log(cv.c), -600.0,
                          log(min(0.18, 0.65*el)))
            ev = exp(logev)
            push!(seeds, [_inveta(el), _inveta(ev), logy])
        end
    end

    for seed in seeds
        candidate = _newton_bubble(seed, T, x, p, cl)
        if candidate !== nothing &&
           _outer_branches(candidate, T, x, p, cl, liquid_segments)
            return candidate
        end
    end

    return _bubble_failure(
        "no distinct mechanically stable vapor-liquid solution passed verification"
    )
end

end