module GrossPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, CalculationError,
       R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = Float64(pi) / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)

struct CalculationError <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

# A second-order univariate jet. Derivatives are actual derivatives,
# not Taylor coefficients. No finite differences enter EOS properties.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end
Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)
Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v+b.v, a.d+b.d, a.dd+b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v+Float64(b), a.d, a.dd)
Base.:+(a::Real, b::Jet) = b+a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a+(-b)
Base.:-(a::Jet, b::Real) = a+(-b)
Base.:-(a::Real, b::Jet) = a+(-b)
Base.:*(a::Jet, b::Jet) =
    Jet(a.v*b.v, a.d*b.v+a.v*b.d,
        a.dd*b.v+2.0*a.d*b.d+a.v*b.dd)
Base.:*(a::Jet, b::Real) =
    Jet(a.v*Float64(b), a.d*Float64(b), a.dd*Float64(b))
Base.:*(a::Real, b::Jet) = b*a

function Base.inv(a::Jet)
    z = inv(a.v)
    Jet(z, -a.d*z^2, 2.0*a.d^2*z^3-a.dd*z^2)
end
Base.:/(a::Jet, b::Jet) = a*inv(b)
Base.:/(a::Jet, b::Real) = a*inv(Float64(b))
Base.:/(a::Real, b::Jet) = a*inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    Jet(a.v^n, n*a.v^(n-1)*a.d,
        n*a.v^(n-1)*a.dd+n*(n-1)*a.v^(n-2)*a.d^2)
end

function Base.exp(a::Jet)
    z = exp(a.v)
    Jet(z, z*a.d, z*(a.dd+a.d^2))
end

function Base.log(a::Jet)
    z = inv(a.v)
    Jet(log(a.v), a.d*z, a.dd*z-a.d^2*z^2)
end

function Base.log1p(a::Jet)
    z = inv(1.0+a.v)
    Jet(log1p(a.v), a.d*z, a.dd*z-a.d^2*z^2)
end

# Gross's full-precision coefficients, including the multipliers in
# PERTPAR for the second-order dispersion polynomial.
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    z = Float64(value)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    z
end

function _vector(value, name)
    value isa AbstractVector || value isa Tuple ||
        throw(ArgumentError("$name must be a vector"))
    z = Float64.(collect(value))
    all(isfinite, z) || throw(ArgumentError("$name must contain finite values"))
    z
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx-1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(z -> z > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z >= 0.0, ee) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i,i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i,i] = 0.0
        for j in (i+1):n
            abs(kk[i,j]-kk[j,i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            z = (kk[i,j]+kk[j,i])/2.0
            kk[i,j] = z
            kk[j,i] = z
        end
    end
    T, xx, Parameters(mm, ss, ee, kk)
end

function _masses(molar_mass_g_mol, n)
    w = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(w) == n || throw(ArgumentError("molar-mass dimensions do not match"))
    all(z -> z > 0.0, w) ||
        throw(ArgumentError("molar masses must be positive"))
    w
end

# This routine also accepts temperature or composition jets.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i]*(1.0-0.12*exp(-3.0*p.epsilon[i]/T)) for i in 1:n]
    mb = zero(T+x[1])
    c1 = zero(mb)
    c2 = zero(mb)
    c3 = zero(mb)
    for i in 1:n
        xm = x[i]*p.m[i]
        mb += xm
        c1 += xm*d[i]
        c2 += xm*d[i]^2
        c3 += xm*d[i]^3
    end
    f = Float64(pi)/6.0
    c0 = f*mb
    c1 *= f
    c2 *= f
    c3 *= f

    q1 = 1.0-1.0/mb
    q2 = q1*(1.0-2.0/mb)
    ap = [AP[j][1]+q1*AP[j][2]+q2*AP[j][3] for j in 1:7]
    bp = [BP[j][1]+q1*BP[j][2]+q2*BP[j][3] for j in 1:7]
    order1 = zero(mb+T)
    order2 = zero(mb+T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i]+p.sigma[j])/2.0
        eij = sqrt(p.epsilon[i])*sqrt(p.epsilon[j])*(1.0-p.kij[i,j])/T
        w = x[i]*x[j]*p.m[i]*p.m[j]*sij^3
        order1 += w*eij
        order2 += w*eij^2
    end
    chain = [x[i]*(1.0-p.m[i]) for i in 1:n]
    (mbar=mb, d=d, c0=c0, c1=c1, c2=c2, c3=c3,
     ap=ap, bp=bp, order1=order1, order2=order2, chain=chain)
end

function _poly(c, z)
    a = zero(c[1]+z)
    for j in length(c):-1:1
        a = a*z+c[j]
    end
    a
end

# Reduced residual Helmholtz energy Ares/(nRT).
# The density-free moment ratios remove the apparent 0/0 singularities
# in Appendix A.6, making eta=0 and very dilute states well defined.
function _energy(eta, b)
    u = 1.0-eta
    aa = 3.0*b.c1*b.c2/(b.c0*b.c3)
    bb = b.c2^3/(b.c0*b.c3^2)
    ahs = aa*eta/u + bb*eta/u^2 + (bb-1.0)*log1p(-eta)
    ahc = b.mbar*ahs
    z2 = eta*b.c2/b.c3
    for i in eachindex(b.d)
        dij = b.d[i]/2.0
        gm1 = eta/u + 3.0*dij*z2/u^2 + 2.0*(dij*z2)^2/u^3
        ahc += b.chain[i]*log1p(gm1)
    end
    # Corrected A.11: C1 is the reciprocal of the entire expression.
    c1 = 1.0 / (1.0+b.mbar*(8.0*eta-2.0*eta^2)/u^4 +
          (1.0-b.mbar)*(20.0*eta-27.0*eta^2+12.0*eta^3-2.0*eta^4)/
          (u*(2.0-eta))^2)
    q = eta/b.c3
    adisp = -2.0*pi*q*_poly(b.ap, eta)*b.order1 -
            pi*q*b.mbar*c1*_poly(b.bp, eta)*b.order2
    ahc+adisp
end

function _point(T, eta, b)
    a = _energy(Jet(eta, 1.0, 0.0), b)
    zr = eta*a.d
    Z = 1.0+zr
    stiffness = 1.0+2.0*eta*a.d+eta^2*a.dd
    factor = R*T/(NUMBER_DENSITY_FACTOR*b.c3)
    (a=a.v, Z=Z, zres=zr, P=factor*eta*Z,
     rho=eta/(NUMBER_DENSITY_FACTOR*b.c3),
     stiffness=stiffness, dp_deta=factor*stiffness)
end

# For a normalized binary composition the directional derivative
# da/dx1 - da/dx2 suffices to obtain both chemical potentials.
# Density is held fixed when the composition jet is evaluated.
function _chemical(T, eta, x, p, b)
    s = _point(T, eta, b)
    base = s.a+s.zres
    q = eta/b.c3
    if length(x) == 1
        mu = [base]
    else
        xj = [Jet(x[1], 1.0, 0.0), Jet(x[2], -1.0, 0.0)]
        bj = _prepare(T, xj, p)
        delta = _energy(q*bj.c3, bj).d
        mu = [base+x[2]*delta, base-x[1]*delta]
    end
    (point=s, mu=mu, q=q)
end

function _bisect(f, left, right)
    a, b = left, right
    fa, fb = f(a), f(b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    isfinite(fa) && isfinite(fb) && signbit(fa) != signbit(fb) ||
        throw(CalculationError("invalid numerical bracket"))
    for iteration in 1:100
        c = (a+b)/2.0
        (c == a || c == b) && return c
        fc = f(c)
        isfinite(fc) || throw(CalculationError("nonfinite function in root search"))
        fc == 0.0 && return c
        if signbit(fc) == signbit(fa)
            a, fa = c, fc
        else
            b, fb = c, fc
        end
    end
    (a+b)/2.0
end

function _minimum_on_interval(f, left, right)
    a, b = left, right
    g = (sqrt(5.0)-1.0)/2.0
    c = b-g*(b-a)
    d = a+g*(b-a)
    fc, fd = f(c), f(d)
    for iteration in 1:48
        if fc < fd
            b, d, fd = d, c, fc
            c = b-g*(b-a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a+g*(b-a)
            fd = f(d)
        end
    end
    fc < fd ? (c, fc) : (d, fd)
end

function _distinct_sorted(values)
    v = sort(Float64.(values))
    result = Float64[]
    for z in v
        if isempty(result) ||
           abs(z-result[end]) > 1.0e-10*max(1.0e-4, abs(z))
            push!(result, z)
        end
    end
    result
end

# Partition the EOS into monotonic pressure intervals. Refinement of
# sampled extrema also detects narrow spinodal pairs near criticality.
function _spinodals(T, b)
    nodes = vcat([0.0],
        exp.(collect(range(log(1.0e-12), log(0.02), length=85))),
        collect(range(0.02, ETA_MAX, length=650)))
    nodes = sort(unique(nodes))
    f(e) = _point(T, e, b).stiffness
    v = [f(e) for e in nodes]
    all(isfinite, v) ||
        throw(CalculationError("nonfinite EOS in density search"))
    roots = Float64[]
    for i in 1:(length(nodes)-1)
        v[i] == 0.0 && push!(roots, nodes[i])
        if signbit(v[i]) != signbit(v[i+1])
            push!(roots, _bisect(f, nodes[i], nodes[i+1]))
        end
    end
    for i in 2:(length(nodes)-1)
        v[i] == 0.0 && continue
        orientation = v[i] > 0.0 ? 1.0 : -1.0
        if orientation*v[i-1] > 0.0 && orientation*v[i+1] > 0.0 &&
           orientation*v[i] < orientation*v[i-1] &&
           orientation*v[i] < orientation*v[i+1]
            e, value = _minimum_on_interval(
                z -> orientation*f(z), nodes[i-1], nodes[i+1])
            if value < 0.0
                push!(roots, _bisect(f, nodes[i-1], e))
                push!(roots, _bisect(f, e, nodes[i+1]))
            end
        end
    end
    _distinct_sorted(roots)
end

function _pressure_root(T, P, b, left, right)
    lo, hi = left, right
    flo = _point(T, lo, b).P-P
    fhi = _point(T, hi, b).P-P
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    factor = R*T/(NUMBER_DENSITY_FACTOR*b.c3)
    e = P/factor
    if !(lo < e < hi)
        e = (lo+hi)/2.0
    end
    best, besterror = e, Inf
    for iteration in 1:120
        s = _point(T, e, b)
        residual = s.P-P
        if abs(residual) < besterror
            best, besterror = e, abs(residual)
        end
        roundoff = 32.0*eps(Float64)*abs(factor*e)*(1.0+abs(s.zres))
        abs(residual) <= 4.0e-12*P+roundoff && return e
        if signbit(residual) == signbit(flo)
            lo, flo = e, residual
        else
            hi, fhi = e, residual
        end
        trial = e-residual/s.dp_deta
        if !isfinite(trial) || !(lo < trial < hi)
            trial = (lo+hi)/2.0
        end
        trial == e && return best
        e = trial
    end
    best
end

function _density_roots(T, P, b; spins=nothing)
    ss = spins === nothing ? _spinodals(T, b) : spins
    cuts = vcat([0.0], ss, [ETA_MAX])
    roots = Float64[]
    for i in 1:(length(cuts)-1)
        lo, hi = cuts[i], cuts[i+1]
        flo = _point(T, lo, b).P-P
        fhi = _point(T, hi, b).P-P
        if flo == 0.0 || fhi == 0.0 || signbit(flo) != signbit(fhi)
            e = _pressure_root(T, P, b, lo, hi)
            s = _point(T, e, b)
            if e > 0.0 && s.Z > 0.0 && s.stiffness > 0.0 &&
               abs(s.P-P) <= 1.0e-5+2.0e-8*P
                push!(roots, e)
            end
        end
    end
    _distinct_sorted(roots)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. Negative pressures
and mechanically unstable states are allowed here and explicitly reported.
Density zero has the continuous ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    b = _prepare(T, xx, p)
    eta = NUMBER_DENSITY_FACTOR*rho*b.c3
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical search domain"))
    s = _point(T, eta, b)
    ok = all(isfinite, (s.P, s.Z, s.a, s.stiffness))
    (P_Pa=s.P, Z=s.Z, Ares_J_mol=R*T*s.a, converged=ok,
     eta=eta, dP_drho_Pa_m3_mol=R*T*s.stiffness,
     mechanically_stable=s.stiffness >= 0.0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density, highest-density, or minimum-Gibbs homogeneous
root for phase = "vapor", "liquid", or "stable", respectively.

Sres_J_mol_K uses the supplied public table's fixed-(T,rho) entropy
departure. Sres_TP_J_mol_K additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xx))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    b = _prepare(T, xx, p)
    roots = _density_roots(T, P, b)
    isempty(roots) &&
        throw(CalculationError("no converged mechanically stable density root"))
    if ph == "vapor"
        eta = roots[1]
    elseif ph == "liquid"
        eta = roots[end]
    else
        scores = [begin
            s = _point(T, e, b)
            s.a+s.zres-log(s.Z)
        end for e in roots]
        eta = roots[argmin(scores)]
    end
    c = _chemical(T, eta, xx, p, b)
    s = c.point
    bt = _prepare(Jet(T, 1.0, 0.0), xx, p)
    aT = _energy(c.q*bt.c3, bt).d
    logZ = log(s.Z)
    lnphi = c.mu .- logZ
    A = R*T*s.a
    U = -R*T^2*aT
    H = U+R*T*s.zres
    Sv = -R*(s.a+T*aT)
    Sp = Sv+R*logZ
    G = R*T*(s.a+s.zres-logZ)
    ok = all(isfinite, (s.rho, s.Z, A, H, Sv, Sp, G)) &&
         all(isfinite, lnphi) && abs(s.P-P) <= 1.0e-5+2.0e-8*P
    ok || throw(CalculationError("nonfinite or unconverged thermodynamic state"))
    (rho_mol_m3=s.rho, rho_kg_m3=s.rho*sum(xx .* masses)/1000.0,
     Z=s.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
     Sres_TP_J_mol_K=Sp, Ures_J_mol=U, Gres_J_mol=G,
     lnphi=lnphi, converged=true, P_Pa=s.P, eta=eta,
     root_count=length(roots), phase=ph,
     dP_drho_Pa_m3_mol=R*T*s.stiffness)
end

function _pure_parameters(p, i)
    Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1,1))
end

function _saturation_at(T, logP, b, spins)
    P = exp(logP)
    rr = _density_roots(T, P, b; spins=spins)
    length(rr) >= 2 || return nothing
    v = _point(T, rr[1], b)
    l = _point(T, rr[end], b)
    l.rho > v.rho*(1.0+1.0e-5) || return nothing
    f = (l.a+l.zres-log(l.Z))-(v.a+v.zres-log(v.Z))
    (f=f, P=P, etaL=rr[end], etaV=rr[1], rhoL=l.rho, rhoV=v.rho)
end

# Pure saturation is also used for exact binary composition endpoints.
function _pure_saturation(T, p)
    b = _prepare(T, [1.0], p)
    spins = _spinodals(T, b)
    length(spins) >= 2 || return nothing
    pp = [_point(T, e, b).P for e in spins]
    upper = maximum(pp)
    upper > 0.0 || return nothing
    lower = max(upper*1.0e-13, max(0.0, minimum(pp))*(1.0+1.0e-9))
    upper *= 1.0-1.0e-9
    lower < upper || return nothing
    previous = nothing
    previous_log = 0.0
    for lp in range(log(lower), log(upper), length=70)
        s = _saturation_at(T, lp, b, spins)
        s === nothing && continue
        abs(s.f) < 2.0e-10 && return s
        if previous !== nothing && signbit(s.f) != signbit(previous.f)
            lo, hi = previous_log, lp
            flo = previous.f
            best = abs(previous.f) < abs(s.f) ? previous : s
            for iteration in 1:90
                mid = (lo+hi)/2.0
                t = _saturation_at(T, mid, b, spins)
                t === nothing && return nothing
                abs(t.f) < abs(best.f) && (best = t)
                abs(t.f) < 2.0e-10 && return t
                if signbit(t.f) == signbit(flo)
                    lo, flo = mid, t.f
                else
                    hi = mid
                end
                hi-lo < 4.0e-14 && break
            end
            abs(best.f) < 1.0e-8 && return best
            return nothing
        end
        previous, previous_log = s, lp
    end
    nothing
end

# Stable logistic formulas retain the small component even when the
# large component rounds to unity.
function _binary_fraction(z)
    if z >= 0.0
        e = exp(-z)
        [1.0/(1.0+e), e/(1.0+e)]
    else
        e = exp(z)
        [e/(1.0+e), 1.0/(1.0+e)]
    end
end

function _eta_from_u(z)
    if z >= 0.0
        ETA_MAX/(1.0+exp(-z))
    else
        e = exp(z)
        ETA_MAX*e/(1.0+e)
    end
end

function _eta_u(eta)
    e = clamp(eta, 1.0e-100, ETA_MAX*(1.0-1.0e-12))
    log(e/(ETA_MAX-e))
end

# Equilibrium residuals avoid log(Z), permitting Newton iterates with
# negative pressure. Final acceptance requires positive pressure and
# positive mechanical stiffness in both phases.
function _bubble_residual(T, x, p, liquid_b, u)
    all(isfinite, u) && maximum(abs.(u)) < 690.0 || return nothing
    etaL, etaV = _eta_from_u(u[1]), _eta_from_u(u[2])
    y = _binary_fraction(u[3])
    vapor_b = _prepare(T, y, p)
    l = _chemical(T, etaL, x, p, liquid_b)
    v = _chemical(T, etaV, y, p, vapor_b)
    l.q > v.q*(1.0+1.0e-6) || return nothing
    logratio = log(l.q)-log(v.q)
    residual = [
        l.point.Z-(v.q/l.q)*v.point.Z,
        logratio+log(x[1])-log(y[1])+l.mu[1]-v.mu[1],
        logratio+log(x[2])-log(y[2])+l.mu[2]-v.mu[2]
    ]
    all(isfinite, residual) || return nothing
    (r=residual, l=l, v=v, y=y, etaL=etaL, etaV=etaV)
end

function _bubble_acceptable(s)
    s === nothing && return false
    pl, pv = s.l.point.P, s.v.point.P
    P = (pl+pv)/2.0
    P > 0.0 && pl > 0.0 && pv > 0.0 &&
        s.l.point.stiffness > 0.0 && s.v.point.stiffness > 0.0 &&
        s.l.q > s.v.q*(1.0+1.0e-5) &&
        maximum(abs.(s.r)) < 5.0e-9 &&
        abs(pl-pv) <= max(1.0e-4, 1.0e-7*P)
end

function _bubble_newton(T, x, p, b, seed)
    u = copy(seed)
    s = _bubble_residual(T, x, p, b, u)
    s === nothing && return nothing
    for iteration in 1:90
        _bubble_acceptable(s) && return s
        jac = zeros(3,3)
        for j in 1:3
            h = 1.0e-5*max(1.0, abs(u[j]))
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            sp = _bubble_residual(T, x, p, b, up)
            sm = _bubble_residual(T, x, p, b, um)
            if sp !== nothing && sm !== nothing
                jac[:,j] = (sp.r-sm.r)/(2.0*h)
            elseif sp !== nothing
                jac[:,j] = (sp.r-s.r)/h
            elseif sm !== nothing
                jac[:,j] = (s.r-sm.r)/h
            else
                return nothing
            end
        end
        step = try
            -(jac \ s.r)
        catch e
            if e isa LinearAlgebra.SingularException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs.(step))
        largest > 3.0 && (step *= 3.0/largest)
        oldnorm = maximum(abs.(s.r))
        accepted = false
        alpha = 1.0
        for line in 1:22
            trial = u+alpha*step
            st = _bubble_residual(T, x, p, b, trial)
            if st !== nothing
                newnorm = maximum(abs.(st.r))
                if newnorm < oldnorm*(1.0-1.0e-4*alpha) ||
                   _bubble_acceptable(st)
                    u, s = trial, st
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    _bubble_acceptable(s) ? s : nothing
end

function _verify_bubble(T, x, p, b, spins, s)
    _bubble_acceptable(s) || return false
    P = (s.l.point.P+s.v.point.P)/2.0
    rl = _density_roots(T, P, b; spins=spins)
    vb = _prepare(T, s.y, p)
    rv = _density_roots(T, P, vb)
    isempty(rl) && return false
    isempty(rv) && return false
    abs(rl[end]-s.etaL) <= 2.0e-5*max(s.etaL, 1.0e-8) &&
        abs(rv[1]-s.etaV) <= 2.0e-5*max(s.etaV, 1.0e-8)
end

function _bubble_failure(n)
    (P_Pa=NaN, y_vapor=fill(NaN, n),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN, converged=false,
     message="No distinct, mechanically stable vapor-liquid solution converged.")
end

function _bubble_output(s)
    (P_Pa=(s.l.point.P+s.v.point.P)/2.0, y_vapor=s.y/sum(s.y),
     rho_liquid_mol_m3=s.l.point.rho,
     rho_vapor_mol_m3=s.v.point.rho, converged=true,
     fugacity_log_residual=maximum(abs.(s.r[2:3])),
     pressure_residual_Pa=s.l.point.P-s.v.point.P)
end

function _ideal_vapor_seed(T, x, p, b, etaL)
    l = _chemical(T, etaL, x, p, b)
    logs = [log(x[i])+l.mu[i] for i in 1:2]
    largest = maximum(logs)
    logsum = largest+log(exp(logs[1]-largest)+exp(logs[2]-largest))
    uy = clamp(logs[1]-logs[2], -600.0, 600.0)
    y = _binary_fraction(uy)
    vb = _prepare(T, y, p)
    qv = l.q*exp(clamp(logsum, -200.0, log(0.5)))
    qv = min(qv, 0.8*ETA_MAX/vb.c3)
    [_eta_u(etaL), _eta_u(qv*vb.c3), uy]
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid equilibrium with specified liquid
composition. Returns converged=false if bounded searches fail or no
distinct vapor-liquid solution is found. Pure endpoints are supported.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(x)
    _masses(molar_mass_g_mol, n)

    if n == 1 || any(z -> z == 0.0, x)
        i = argmax(x)
        sat = _pure_saturation(T, _pure_parameters(p, i))
        sat === nothing && return _bubble_failure(n)
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL,
                rho_vapor_mol_m3=sat.rhoV, converged=true,
                fugacity_log_residual=abs(sat.f))
    end

    b = _prepare(T, x, p)
    spins = _spinodals(T, b)
    scale = R*T/(NUMBER_DENSITY_FACTOR*b.c3)
    seeds = Vector{Float64}[]

    # Raoult-like initialization uses pure EOS calculations only.
    pure1 = _pure_saturation(T, _pure_parameters(p, 1))
    pure2 = _pure_saturation(T, _pure_parameters(p, 2))
    if pure1 !== nothing && pure2 !== nothing
        P0 = x[1]*pure1.P+x[2]*pure2.P
        y0 = [x[1]*pure1.P/P0, x[2]*pure2.P/P0]
        rr = _density_roots(T, P0, b; spins=spins)
        if !isempty(rr)
            vb = _prepare(T, y0, p)
            qv = NUMBER_DENSITY_FACTOR*P0/(R*T)
            if qv < rr[end]/b.c3 && qv*vb.c3 < ETA_MAX
                push!(seeds, [_eta_u(rr[end]), _eta_u(qv*vb.c3),
                              log(y0[1])-log(y0[2])])
            end
        end
    end

    liquid_etas = Float64[]
    for f in (1.0e-8, 1.0e-5, 1.0e-3, 0.02, 0.1, 0.5, 2.0)
        rr = _density_roots(T, scale*f, b; spins=spins)
        if !isempty(rr) && rr[end] > 0.01
            e = rr[end]
            if all(z -> abs(z-e) > 1.0e-4, liquid_etas)
                push!(liquid_etas, e)
            end
        end
    end
    append!(liquid_etas, [0.08, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.70])
    for e in liquid_etas
        push!(seeds, _ideal_vapor_seed(T, x, p, b, e))
    end

    for seed in seeds
        s = _bubble_newton(T, x, p, b, seed)
        if s !== nothing && _verify_bubble(T, x, p, b, spins, s)
            return _bubble_output(s)
        end
    end

    # Additional composition and density starts address highly asymmetric
    # mixtures without using component identities or a property database.
    for etaL in (0.15, 0.35, 0.55, 0.68),
        y1 in (0.01, 0.1, 0.5, 0.9, 0.99)
        y = [y1, 1.0-y1]
        vb = _prepare(T, y, p)
        ql = etaL/b.c3
        qv = min(0.02*ql, 0.15/vb.c3)
        seed = [_eta_u(etaL), _eta_u(qv*vb.c3), log(y1)-log1p(-y1)]
        s = _bubble_newton(T, x, p, b, seed)
        if s !== nothing && _verify_bubble(T, x, p, b, spins, s)
            return _bubble_output(s)
        end
    end
    _bubble_failure(n)
end

end