module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError

const R = 8.31446261815324
const NA = 6.02214076e23
const MOL_TO_NUMBER_A3 = NA * 1e-30
const ETA_MAX = Float64(pi / (3 * sqrt(2))) - 1e-10

"""
A numerical calculation could not produce a verified result.
Invalid user inputs instead raise ArgumentError.
"""
struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# Second-order directional differentiation. The fields are the value,
# first derivative, and second derivative, not Taylor coefficients.
# This small internal type avoids external automatic-differentiation packages.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end
Base.:+(a::Jet, b::Jet) = Jet(a.v+b.v, a.d+b.d, a.dd+b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v+b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b+a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a+(-b)
Base.:-(a::Jet, b::Real) = Jet(a.v-b, a.d, a.dd)
Base.:-(a::Real, b::Jet) = a+(-b)
Base.:*(a::Jet, b::Jet) =
    Jet(a.v*b.v, a.d*b.v+a.v*b.d,
        a.dd*b.v+2*a.d*b.d+a.v*b.dd)
Base.:*(a::Jet, b::Real) = Jet(a.v*b, a.d*b, a.dd*b)
Base.:*(a::Real, b::Jet) = b*a
Base.inv(a::Jet) =
    Jet(inv(a.v), -a.d/a.v^2, 2*a.d^2/a.v^3-a.dd/a.v^2)
Base.:/(a::Jet, b::Jet) = a*inv(b)
Base.:/(a::Jet, b::Real) = a*inv(b)
Base.:/(a::Real, b::Jet) = a*inv(b)
function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0, 0.0, 0.0)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    Jet(a.v^n, n*a.v^(n-1)*a.d,
        n*a.v^(n-1)*a.dd+n*(n-1)*a.v^(n-2)*a.d^2)
end
function Base.exp(a::Jet)
    v = exp(a.v)
    Jet(v, v*a.d, v*(a.dd+a.d^2))
end
Base.log(a::Jet) = Jet(log(a.v), a.d/a.v, a.dd/a.v-a.d^2/a.v^2)
Base.log1p(a::Jet) =
    Jet(log1p(a.v), a.d/(1+a.v), a.dd/(1+a.v)-a.d^2/(1+a.v)^2)

# Gross's supplied coefficient precision is retained.
# Rows correspond to powers eta^0 through eta^6.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)
const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2*1.11913959304690, 2*0.34975477607218, -2*0.12787874908050),
    (-3*1.33419498282114, 3*1.29752244631769, -3*3.05195205099107),
    (-4*5.25089420371162, -4*4.30386791194303, 4*5.16051899359931),
    (5*5.37112827253230, 5*38.5344528930499, -5*7.76088601041257),
    (6*34.4252230677698, -6*26.9710769414608, 6*15.6044623461691),
    (-7*50.8003365888685, -7*23.6010990650801, -7*4.23812936930675)
)

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    q = Float64.(collect(v))
    all(isfinite, q) || throw(ArgumentError("$label must contain finite values"))
    q
end

function _positive(v, label)
    q = Float64(v)
    isfinite(q) && q > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    q
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "segment numbers")
    ss = _vector(sigma, "segment diameters")
    ee = _vector(epsilon, "energy parameters")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> v > 0, mm) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, ss) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0, ee) || throw(ArgumentError("energy parameters must be positive"))
    all(v -> v >= 0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx-1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:i-1
            abs(kk[i, j]-kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j]+kk[j, i])/2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    (T=t, x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _masses(masses, n)
    w = _vector(masses, "molar masses")
    length(w) == n || throw(ArgumentError("molar mass vector has incorrect length"))
    all(v -> v > 0, w) || throw(ArgumentError("molar masses must be positive"))
    w
end

# Density-independent expressions. T and x may contain directional jets.
# Composition is deliberately not normalized here: chemical potentials require
# unconstrained composition partial derivatives before the projection in A.33.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i]*(1-0.12*exp(-3*epsilon[i]/T)) for i in 1:n]
    c = ntuple(4) do k
        q = 0.0
        for i in 1:n
            q = q+x[i]*m[i]*d[i]^(k-1)
        end
        (pi/6)*q
    end
    mb = 0.0
    for i in 1:n
        mb = mb+x[i]*m[i]
    end
    f1 = (mb-1)/mb
    f2 = f1*(mb-2)/mb
    aa = [AP[k][1]+f1*AP[k][2]+f2*AP[k][3] for k in 1:7]
    bb = [BP[k][1]+f1*BP[k][2]+f2*BP[k][3] for k in 1:7]
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sij = (sigma[i]+sigma[j])/2
        eij = sqrt(epsilon[i])*sqrt(epsilon[j])*(1-kij[i, j])/T
        weight = x[i]*x[j]*m[i]*m[j]*sij^3
        s1 = s1+weight*eij
        s2 = s2+weight*eij^2
    end
    (d=d, c=c, mb=mb, aa=aa, bb=bb, s1=s1, s2=s2, x=x, m=m)
end

# Dimensionless residual molar Helmholtz energy a = Ares/(R*T).
# r is molecular number density in angstrom^-3.
# Factored moments eliminate every division by density, including at r=0.
function _helmholtz(r, q)
    c0, c1, c2, c3 = q.c
    eta = r*c3
    u = 1-eta
    hs = 3*r*c1*c2/(c0*u) +
         r*c2^3/(c0*c3*u^2) +
         (c2^3/(c0*c3^2)-1)*log1p(-eta)
    hc = q.mb*hs
    z2 = r*c2
    for i in eachindex(q.x)
        h = q.d[i]/2
        gm1 = eta/u+3*h*z2/u^2+2*(h*z2)^2/u^3
        hc = hc+q.x[i]*(1-q.m[i])*log1p(gm1)
    end
    i1 = q.aa[7]
    i2 = q.bb[7]
    for k in 6:-1:1
        i1 = i1*eta+q.aa[k]
        i2 = i2*eta+q.bb[k]
    end
    # The inverse on the full right side of A.11 is essential.
    C1 = 1/(1+q.mb*(8*eta-2*eta^2)/u^4+
        (1-q.mb)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/
        (u*(2-eta))^2)
    hc-2*pi*r*i1*q.s1-pi*r*q.mb*C1*i2*q.s2
end

function _pz(q, eta)
    a = _helmholtz(Jet(eta, 1.0, 0.0)/q.c[4], q)
    z = 1+eta*a.d
    slope = 1+2*eta*a.d+eta^2*a.dd
    (a=a.v, Z=z, slope=slope)
end

function _bisect_slope(q, lo, hi)
    fl = _pz(q, lo).slope
    for unused in 1:75
        mid = (lo+hi)/2
        fm = _pz(q, mid).slope
        if hi-lo <= 4e-14*max(1.0, abs(mid))
            return mid
        end
        if (fl > 0) == (fm > 0)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    (lo+hi)/2
end

function _minimum_slope(q, lo, hi)
    g = (sqrt(5)-1)/2
    a = hi-g*(hi-lo)
    b = lo+g*(hi-lo)
    fa = _pz(q, a).slope
    fb = _pz(q, b).slope
    for unused in 1:48
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi-g*(hi-lo)
            fa = _pz(q, a).slope
        else
            lo = a
            a = b
            fa = fb
            b = lo+g*(hi-lo)
            fb = _pz(q, b).slope
        end
    end
    fa < fb ? a : b
end

# Locate spinodals first, so pressure inversion is bracketed on monotonic
# mechanically stable intervals. A local minimum search supplements the grid
# near critical conditions where a negative-slope interval can be narrow.
function _isotherm(T, q)
    scale = R*T/(MOL_TO_NUMBER_A3*q.c[4])
    isfinite(scale) && scale > 0 ||
        throw(ConvergenceError("invalid numerical pressure scale"))
    grid = vcat(0.0,
        exp.(range(log(1e-14), log(0.02), length=90)),
        collect(range(0.02, ETA_MAX, length=601))[2:end])
    slopes = [_pz(q, e).slope for e in grid]
    all(isfinite, slopes) ||
        throw(ConvergenceError("nonfinite isotherm derivative"))
    spins = Float64[]
    for j in 1:length(grid)-1
        if slopes[j] == 0
            push!(spins, grid[j])
        elseif (slopes[j] > 0) != (slopes[j+1] > 0)
            push!(spins, _bisect_slope(q, grid[j], grid[j+1]))
        end
    end
    for j in 2:length(grid)-1
        if 0 < slopes[j] < 0.75 &&
           slopes[j] < slopes[j-1] && slopes[j] < slopes[j+1] &&
           slopes[j-1] > 0 && slopes[j+1] > 0
            emin = _minimum_slope(q, grid[j-1], grid[j+1])
            if _pz(q, emin).slope < 0
                push!(spins, _bisect_slope(q, grid[j-1], emin))
                push!(spins, _bisect_slope(q, emin, grid[j+1]))
            end
        end
    end
    sort!(spins)
    cuts = Float64[0.0]
    for e in spins
        if e > cuts[end]+4e-13 && e < ETA_MAX-4e-13
            push!(cuts, e)
        end
    end
    push!(cuts, ETA_MAX)
    intervals = NTuple{4,Float64}[]
    for j in 1:length(cuts)-1
        lo, hi = cuts[j], cuts[j+1]
        if _pz(q, (lo+hi)/2).slope > 0
            pl = scale*lo*_pz(q, lo).Z
            ph = scale*hi*_pz(q, hi).Z
            if isfinite(pl) && isfinite(ph) && ph > pl
                push!(intervals, (lo, hi, pl, ph))
            end
        end
    end
    isempty(intervals) &&
        throw(ConvergenceError("no mechanically stable density interval found"))
    (T=T, q=q, scale=scale, intervals=intervals)
end

function _root_in(iso, P, interval)
    lo, hi, pl, ph = interval
    (P < pl || P > ph) && return nothing
    P == pl && return lo
    P == ph && return hi
    eta = lo == 0 ? clamp(P/iso.scale, nextfloat(lo), prevfloat(hi)) :
                   (lo+hi)/2
    for unused in 1:110
        v = _pz(iso.q, eta)
        f = iso.scale*eta*v.Z-P
        tol = max(5e-11*P, 128*eps(Float64)*iso.scale*max(eta, 1e-30))
        abs(f) <= tol && return eta
        if f > 0
            hi = eta
        else
            lo = eta
        end
        nexteta = eta-f/(iso.scale*v.slope)
        if !isfinite(nexteta) || !(lo < nexteta < hi)
            nexteta = (lo+hi)/2
        end
        if nexteta == eta || nexteta == lo || nexteta == hi
            abs(f) <= 8*tol && return eta
            return nothing
        end
        eta = nexteta
    end
    nothing
end

function _roots(iso, P)
    out = Float64[]
    for interval in iso.intervals
        e = _root_in(iso, P, interval)
        e === nothing || push!(out, e)
    end
    isempty(out) && throw(ConvergenceError(
        "no converged positive-density root below the close-packing limit"))
    sort!(out)
    out
end

function _select_root(iso, P, phase)
    roots = _roots(iso, P)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    lowest = Inf
    for eta in roots
        p = _pz(iso.q, eta)
        p.Z > 0 || continue
        g = p.a+p.Z-1-log(p.Z)
        if g < lowest
            best = eta
            lowest = g
        end
    end
    isfinite(lowest) || throw(ConvergenceError("no positive-pressure root"))
    best
end

function _point(T, r, x, m, sigma, epsilon, kij, q)
    ar = _helmholtz(Jet(r, 1.0, 0.0), q)
    Z = 1+r*ar.d
    Z > 0 && isfinite(Z) ||
        throw(ConvergenceError("fugacity requires positive compressibility"))
    n = length(x)
    grad = zeros(n)
    if n > 1
        for k in 1:n
            xj = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
            cq = _prepare(T, xj, m, sigma, epsilon, kij)
            grad[k] = _helmholtz(r, cq).d
        end
    end
    projection = sum(x .* grad)
    common = ar.v+Z-1-log(Z)-projection
    lnphi = [common+grad[i] for i in 1:n]
    all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite fugacity coefficient"))
    (a=ar.v, Z=Z, lnphi=lnphi,
     dP_drho=R*T*(1+2*r*ar.d+r^2*ar.dd))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at specified molar density. No density root is
selected. Zero density is supported through the exact ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    v = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    q = _prepare(v.T, v.x, v.m, v.sigma, v.epsilon, v.kij)
    eta = rho*MOL_TO_NUMBER_A3*q.c[4]
    0 <= eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the allowed packing-fraction range"))
    if rho == 0
        return (P_Pa=0.0, Z=1.0, Ares_J_mol=0.0, eta=0.0,
                dP_drho=R*v.T, mechanically_stable=true, converged=true)
    end
    p = _pz(q, eta)
    P = rho*R*v.T*p.Z
    A = R*v.T*p.a
    all(isfinite, (P, p.Z, A, p.slope)) ||
        throw(ConvergenceError("nonfinite fixed-density result"))
    (P_Pa=P, Z=p.Z, Ares_J_mol=A, eta=eta,
     dP_drho=R*v.T*p.slope, mechanically_stable=p.slope > 0, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density mechanically stable root for "vapor", the
highest-density root for "liquid", or the lowest homogeneous Gibbs-energy
root for "stable".

Sres_J_mol_K uses the supplied public table's fixed-(T,rho) ideal-gas
reference. Sres_TP_J_mol_K additionally includes R*log(Z), as in paper A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    v = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(v.x))
    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    q = _prepare(v.T, v.x, v.m, v.sigma, v.epsilon, v.kij)
    iso = _isotherm(v.T, q)
    eta = _select_root(iso, P, ph)
    r = eta/q.c[4]
    p = _point(v.T, r, v.x, v.m, v.sigma, v.epsilon, v.kij, q)
    tq = _prepare(Jet(v.T, 1.0, 0.0), v.x, v.m, v.sigma, v.epsilon, v.kij)
    aT = _helmholtz(r, tq).d
    A = R*v.T*p.a
    H = R*v.T*(-v.T*aT+p.Z-1)
    Srho = R*(-v.T*aT-p.a)
    STP = Srho+R*log(p.Z)
    GTP = R*v.T*(p.a+p.Z-1-log(p.Z))
    rho = r/MOL_TO_NUMBER_A3
    all(isfinite, (rho, A, H, Srho, STP, GTP)) ||
        throw(ConvergenceError("nonfinite thermodynamic property"))
    (rho_mol_m3=rho,
     rho_kg_m3=rho*sum(v.x .* masses)/1000,
     P_Pa=rho*R*v.T*p.Z, Z=p.Z,
     Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Srho,
     Sres_TP_J_mol_K=STP, Gres_TP_J_mol=GTP,
     lnphi=p.lnphi, eta=eta, dP_drho=p.dP_drho,
     phase=ph, converged=true)
end

_logadd(a, b) = max(a, b)+log1p(exp(-abs(a-b)))
_softplus(a) = max(a, 0.0)+log1p(exp(-abs(a)))

function _vapor_composition(w)
    l1 = -_softplus(-w)
    l2 = -_softplus(w)
    ([exp(l1), exp(l2)], (l1, l2))
end

# Pure saturation is also used to provide independent binary initial guesses.
function _saturation(T, m, sigma, epsilon)
    x = [1.0]
    k = zeros(1, 1)
    q = _prepare(T, x, m, sigma, epsilon, k)
    iso = _isotherm(T, q)
    length(iso.intervals) >= 2 || return nothing
    iv = first(iso.intervals)
    il = last(iso.intervals)
    high = min(iv[4], il[4])
    high > 0 || return nothing
    low = max(il[3], high*1e-14)
    0 < low < high || return nothing
    function residual(lp)
        P = exp(lp)
        ev = _root_in(iso, P, iv)
        el = _root_in(iso, P, il)
        (ev === nothing || el === nothing) && return nothing
        pv, pl = _pz(q, ev), _pz(q, el)
        (pv.Z > 0 && pl.Z > 0) || return nothing
        f = pl.a+pl.Z-1-log(pl.Z)-(pv.a+pv.Z-1-log(pv.Z))
        (f=f, P=P, ev=ev, el=el)
    end
    # Move slightly inside the spinodal pressure bounds.
    lps = range(log(low)+1e-11, log(high)-1e-11, length=100)
    previous = nothing
    previous_lp = 0.0
    for lp in lps
        cur = residual(lp)
        cur === nothing && continue
        if abs(cur.f) < 2e-10 && cur.el > cur.ev*1.001
            return (P=cur.P,
                rhoL=cur.el/q.c[4]/MOL_TO_NUMBER_A3,
                rhoV=cur.ev/q.c[4]/MOL_TO_NUMBER_A3)
        end
        if previous !== nothing && (cur.f > 0) != (previous.f > 0)
            lo, hi = previous_lp, lp
            fl = previous.f
            for unused in 1:85
                mid = (lo+hi)/2
                z = residual(mid)
                z === nothing && return nothing
                if abs(z.f) < 2e-10 || hi-lo < 2e-11
                    z.el > z.ev*1.001 || return nothing
                    return (P=z.P,
                        rhoL=z.el/q.c[4]/MOL_TO_NUMBER_A3,
                        rhoV=z.ev/q.c[4]/MOL_TO_NUMBER_A3)
                end
                if (z.f > 0) == (fl > 0)
                    lo = mid
                    fl = z.f
                else
                    hi = mid
                end
            end
            return nothing
        end
        previous = cur
        previous_lp = lp
    end
    nothing
end

function _bubble_eval(v, liquid_iso, lp, w)
    isfinite(lp) && isfinite(w) && abs(lp) < 650 && abs(w) < 650 ||
        throw(ConvergenceError("bubble iterate is outside numerical bounds"))
    P = exp(lp)
    el = _root_in(liquid_iso, P, last(liquid_iso.intervals))
    el === nothing && throw(ConvergenceError("liquid branch is unavailable"))
    y, logy = _vapor_composition(w)
    qv = _prepare(v.T, y, v.m, v.sigma, v.epsilon, v.kij)
    vi = _isotherm(v.T, qv)
    ev = _root_in(vi, P, first(vi.intervals))
    ev === nothing && throw(ConvergenceError("vapor branch is unavailable"))
    rl = el/liquid_iso.q.c[4]
    rv = ev/qv.c[4]
    rl > 1.001*rv ||
        throw(ConvergenceError("coincident or reversed phase densities"))
    pl = _point(v.T, rl, v.x, v.m, v.sigma, v.epsilon, v.kij, liquid_iso.q)
    pv = _point(v.T, rv, y, v.m, v.sigma, v.epsilon, v.kij, qv)
    pl.dP_drho > 0 && pv.dP_drho > 0 ||
        throw(ConvergenceError("bubble iterate is mechanically unstable"))
    f = (log(v.x[1])+pl.lnphi[1]-logy[1]-pv.lnphi[1],
         log(v.x[2])+pl.lnphi[2]-logy[2]-pv.lnphi[2])
    (f=f, P=P, y=y, rhoL=rl/MOL_TO_NUMBER_A3,
     rhoV=rv/MOL_TO_NUMBER_A3, logy=logy)
end

function _try_numerical(f)
    try
        f()
    catch err
        if err isa ConvergenceError || err isa DomainError || err isa OverflowError
            nothing
        else
            rethrow()
        end
    end
end

_merit(b) = b.f[1]^2+b.f[2]^2

function _solve_bubble_seed(evaluate, lp0, w0)
    lp, w = lp0, w0
    base = evaluate(lp, w)
    base === nothing && return nothing
    for unused in 1:55
        maximum(abs, base.f) < 2e-9 && return base
        h = 1e-4
        J = zeros(2, 2)
        usable = true
        for j in 1:2
            dl, dw = j == 1 ? (h, 0.0) : (0.0, h)
            plus = evaluate(lp+dl, w+dw)
            minus = evaluate(lp-dl, w-dw)
            if plus !== nothing && minus !== nothing
                for i in 1:2
                    J[i, j] = (plus.f[i]-minus.f[i])/(2*h)
                end
            elseif plus !== nothing
                for i in 1:2
                    J[i, j] = (plus.f[i]-base.f[i])/h
                end
            elseif minus !== nothing
                for i in 1:2
                    J[i, j] = (base.f[i]-minus.f[i])/h
                end
            else
                usable = false
            end
        end
        directions = Tuple{Float64,Float64}[]
        f1, f2 = base.f
        if usable
            a, b, c, d = J[1,1], J[1,2], J[2,1], J[2,2]
            determinant = a*d-b*c
            if isfinite(determinant) && abs(determinant) > 1e-13
                push!(directions, ((-d*f1+b*f2)/determinant,
                                   (c*f1-a*f2)/determinant))
            end
            # A regularized least-squares direction helps near singularity.
            aa = a*a+c*c+1e-3
            bb = a*b+c*d
            dd = b*b+d*d+1e-3
            g1 = a*f1+c*f2
            g2 = b*f1+d*f2
            den = aa*dd-bb^2
            if isfinite(den) && den > 0
                push!(directions, ((-dd*g1+bb*g2)/den,
                                   (bb*g1-aa*g2)/den))
            end
        end
        # Fugacity successive substitution supplies an independent fallback.
        logS = _logadd(base.logy[1]+f1, base.logy[2]+f2)
        push!(directions, (logS, f1-f2))
        accepted = false
        oldmerit = _merit(base)
        for direction in directions
            dp, dw = direction
            all(isfinite, (dp, dw)) || continue
            shrink = max(1.0, abs(dp)/1.5, abs(dw)/3.0)
            dp /= shrink
            dw /= shrink
            for k in 0:11
                fraction = 0.5^k
                nl, nw = lp+fraction*dp, w+fraction*dw
                trial = evaluate(nl, nw)
                if trial !== nothing && _merit(trial) < oldmerit
                    lp, w, base = nl, nw, trial
                    accepted = true
                    break
                end
            end
            accepted && break
        end
        accepted || return nothing
    end
    maximum(abs, base.f) < 2e-9 ? base : nothing
end

function _bounded_seed(v, liquid_iso, lp, w)
    y, unused = _vapor_composition(w)
    qv = _prepare(v.T, y, v.m, v.sigma, v.epsilon, v.kij)
    vi = _isotherm(v.T, qv)
    low = max(0.0, last(liquid_iso.intervals)[3], first(vi.intervals)[3])
    high = min(last(liquid_iso.intervals)[4], first(vi.intervals)[4])
    isfinite(high) && high > low || return nothing
    P = exp(clamp(lp, -600.0, 600.0))
    if P <= low
        P = low+0.02*(high-low)
    elseif P >= high
        P = high-0.02*(high-low)
    end
    P > 0 || return nothing
    (log(P), w)
end

function _bubble_failure(message)
    (P_Pa=NaN, y_vapor=[NaN, NaN],
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     fugacity_log_residual=Inf, converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid bubble point. Solves component fugacity
equalities with normalized vapor composition. Pure endpoints are supported.
Returns converged=false if a separated, mechanically stable solution is
not obtained. This is not a global liquid-liquid or multiphase stability test.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    v = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(v.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    if any(==(0.0), v.x)
        i = v.x[1] > 0 ? 1 : 2
        sat = _try_numerical(() ->
            _saturation(v.T, [v.m[i]], [v.sigma[i]], [v.epsilon[i]]))
        sat === nothing && return _bubble_failure("pure endpoint has no resolved saturation")
        return (P_Pa=sat.P, y_vapor=copy(v.x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                fugacity_log_residual=0.0, converged=true,
                message="pure-component endpoint saturation")
    end
    ql = _prepare(v.T, v.x, v.m, v.sigma, v.epsilon, v.kij)
    li = _try_numerical(() -> _isotherm(v.T, ql))
    li === nothing && return _bubble_failure("liquid isotherm could not be resolved")
    seeds = Tuple{Float64,Float64}[]
    sats = [_try_numerical(() ->
        _saturation(v.T, [v.m[i]], [v.sigma[i]], [v.epsilon[i]])) for i in 1:2]
    if all(s -> s !== nothing, sats)
        w1 = v.x[1]*sats[1].P
        w2 = v.x[2]*sats[2].P
        if w1 > 0 && w2 > 0
            push!(seeds, (log(w1+w2), log(w1)-log(w2)))
        end
    end
    interval = last(li.intervals)
    pref = max(1e4, max(interval[3], 0.0)*1.02+1.0)
    references = [pref, 1e5, 1e6, 0.03*li.scale, 0.1*li.scale, 0.3*li.scale]
    for reference in references
        el = _root_in(li, reference, interval)
        el === nothing && continue
        r = el/ql.c[4]
        p = _try_numerical(() ->
            _point(v.T, r, v.x, v.m, v.sigma, v.epsilon, v.kij, ql))
        p === nothing && continue
        lw1 = log(v.x[1])+log(reference)+p.lnphi[1]
        lw2 = log(v.x[2])+log(reference)+p.lnphi[2]
        lp = _logadd(lw1, lw2)
        w = lw1-lw2
        if isfinite(lp) && isfinite(w)
            for factor in (1.0, 0.7, 1.3, 0.35, 2.0)
                push!(seeds, (lp+log(factor), w))
            end
        end
    end
    evaluations = Ref(0)
    function evaluate(lp, w)
        evaluations[] += 1
        evaluations[] > 1400 && return nothing
        _try_numerical(() -> _bubble_eval(v, li, lp, w))
    end
    for seed in seeds
        evaluations[] > 1400 && break
        bounded = _try_numerical(() -> _bounded_seed(v, li, seed[1], seed[2]))
        bounded === nothing && continue
        answer = _solve_bubble_seed(evaluate, bounded[1], bounded[2])
        if answer !== nothing
            # Re-evaluate the final equations; no stale phase properties.
            final = _try_numerical(() ->
                _bubble_eval(v, li, log(answer.P),
                    log(answer.y[1])-log(answer.y[2])))
            if final !== nothing && maximum(abs, final.f) < 5e-9
                yy = final.y/sum(final.y)
                return (P_Pa=final.P, y_vapor=yy,
                    rho_liquid_mol_m3=final.rhoL,
                    rho_vapor_mol_m3=final.rhoV,
                    fugacity_log_residual=maximum(abs, final.f),
                    converged=true, message="component fugacity equalities converged")
            end
        end
    end
    _bubble_failure("no separated vapor-liquid bubble point converged within the search budget")
end

end