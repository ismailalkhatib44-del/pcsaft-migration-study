module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point
export R, AVOGADRO, BOLTZMANN

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const PI = Float64(pi)
const ETA_MAX = PI / (3.0 * sqrt(2.0))

# Second-order directional differential number. The third field is the
# second derivative, not a Taylor-series coefficient.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Base.zero(::Type{Jet}) = Jet(0.0, 0.0, 0.0)
Base.zero(::Jet) = zero(Jet)
Base.one(::Type{Jet}) = Jet(1.0, 0.0, 0.0)
Base.one(::Jet) = one(Jet)
Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)
Base.:*(a::Jet, b::Jet) =
    Jet(a.v*b.v, a.d*b.v + a.v*b.d,
        a.dd*b.v + 2.0*a.d*b.d + a.v*b.dd)
Base.:*(a::Jet, b::Real) = Jet(a.v*b, a.d*b, a.dd*b)
Base.:*(a::Real, b::Jet) = b*a

function Base.inv(a::Jet)
    q = inv(a.v)
    return Jet(q, -a.d*q^2, 2.0*a.d^2*q^3 - a.dd*q^2)
end

Base.:/(a::Jet, b::Jet) = a*inv(b)
Base.:/(a::Jet, b::Real) = a*inv(b)
Base.:/(a::Real, b::Jet) = a*inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(Jet)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return Jet(a.v^n, n*a.v^(n-1)*a.d,
               n*a.v^(n-1)*a.dd + n*(n-1)*a.v^(n-2)*a.d^2)
end

function Base.exp(a::Jet)
    e = exp(a.v)
    return Jet(e, e*a.d, e*(a.dd + a.d^2))
end

function Base.log(a::Jet)
    q = inv(a.v)
    return Jet(log(a.v), a.d*q, a.dd*q - a.d^2*q^2)
end

function Base.log1p(a::Jet)
    q = inv(1.0 + a.v)
    return Jet(log1p(a.v), a.d*q, a.dd*q - a.d^2*q^2)
end

# Full-precision constants from PERTPAR in the supplied Gross source.
# Columns correspond to the constant, (m-1)/m, and (m-1)(m-2)/m^2.
const ACOEF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const BCOEF = (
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

function _vector(a, name)
    (a isa AbstractVector || a isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    v = Float64.(collect(a))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    return v
end

function _positive(a, name)
    v = Float64(a)
    (isfinite(v) && v > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _composition(a, n)
    x = _vector(a, "composition")
    length(x) == n || throw(DimensionMismatch("composition has the wrong length"))
    all(t -> t >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(x)
    (s > 0.0 && abs(s - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    return x ./ s
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    mm = _vector(m, "m")
    n = length(mm)
    n >= 1 || throw(ArgumentError("at least one component is required"))
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    (length(ss) == n && length(ee) == n) ||
        throw(DimensionMismatch("parameter vectors must have equal lengths"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        kk[i, i] = 0.0
        for j in (i+1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i])/2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return t, _composition(x, n), Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    v = _vector(mass, "molar_mass_g_mol")
    length(v) == n || throw(DimensionMismatch("molar masses have the wrong length"))
    all(t -> t > 0.0, v) || throw(ArgumentError("molar masses must be positive"))
    return v
end

# This routine deliberately does not normalize x: its differentiated
# versions must retain the prescribed composition directions.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i]*(1.0 - 0.12*exp(-3.0*p.epsilon[i]/T)) for i in 1:n]
    q = [PI/6.0 * sum(x[i]*p.m[i]*d[i]^j for i in 1:n) for j in 0:3]
    mbar = sum(x[i]*p.m[i] for i in 1:n)
    f = (mbar - 1.0)/mbar
    g = f*(mbar - 2.0)/mbar
    a = [v[1] + f*v[2] + g*v[3] for v in ACOEF]
    b = [v[1] + f*v[2] + g*v[3] for v in BCOEF]
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j])/2.0
        eij = sqrt(p.epsilon[i]*p.epsilon[j])*(1.0 - p.kij[i, j])/T
        w = x[i]*x[j]*p.m[i]*p.m[j]*sigmaij^3
        s1 = s1 + w*eij
        s2 = s2 + w*eij^2
    end
    return (; T, x, p, d, q, mbar, a, b, s1, s2)
end

function _poly(coefficients, eta)
    v = coefficients[end]
    for i in (length(coefficients)-1):-1:1
        v = v*eta + coefficients[i]
    end
    return v
end

# Reduced residual molar Helmholtz energy, a = Ares/(RT).
# Moment ratios have been simplified before evaluation, making eta=0
# regular without divisions by density or by eta.
function _helm(eta, c)
    u = 1.0 - eta
    rho_number = eta/c.q[4]
    ca = c.q[2]*c.q[3]/(c.q[1]*c.q[4])
    cb = c.q[3]^3/(c.q[1]*c.q[4]^2)
    ahs = 3.0*ca*eta/u + cb*eta/u^2 + (cb - 1.0)*log1p(-eta)
    ahc = c.mbar*ahs
    z2 = rho_number*c.q[3]
    for i in eachindex(c.x)
        h = c.d[i]/2.0
        gm1 = eta/u + 3.0*h*z2/u^2 + 2.0*(h*z2)^2/u^3
        ahc = ahc - c.x[i]*(c.p.m[i] - 1.0)*log1p(gm1)
    end
    den = 1.0 + c.mbar*(8.0*eta - 2.0*eta^2)/u^4 +
          (1.0 - c.mbar)*(20.0*eta - 27.0*eta^2 +
                          12.0*eta^3 - 2.0*eta^4)/(u*(2.0 - eta))^2
    c1 = 1.0/den
    adisp = -PI*rho_number*(2.0*_poly(c.a, eta)*c.s1 +
                             c.mbar*c1*_poly(c.b, eta)*c.s2)
    return ahc + adisp
end

function _pressure_eta(eta::Float64, c)
    a = _helm(Jet(eta, 1.0, 0.0), c)
    Z = 1.0 + eta*a.d
    scale = R*c.T/(NUMBER_DENSITY_FACTOR*c.q[4])
    P = scale*eta*Z
    slope = scale*(Z + eta*(a.d + eta*a.dd))
    return (; P, Z, a=a.v, slope)
end

# Chemical-potential derivatives use n-1 independent simplex directions.
# They exactly implement a_xk - sum(x_j*a_xj), including the derivative
# of the explicit chain weights in Appendix A.4.
function _context(T, x, p)
    c = _prepare(T, x, p)
    tangents = [_prepare(T,
        [Jet(x[j], j == k ? 1.0 : (j == length(x) ? -1.0 : 0.0), 0.0)
         for j in eachindex(x)], p) for k in 1:(length(x)-1)]
    return (; c, tangents)
end

function _chemical(rho, ctx)
    c = ctx.c
    rn = rho*NUMBER_DENSITY_FACTOR
    eta = rn*c.q[4]
    a = _helm(Jet(eta, 1.0, 0.0), c)
    zr = eta*a.d
    Z = 1.0 + zr
    diffs = [_helm(rn*t.q[4], t).d for t in ctx.tangents]
    weighted = 0.0
    for i in eachindex(diffs)
        weighted += c.x[i]*diffs[i]
    end
    common = a.v + zr - weighted
    mu = fill(common, length(c.x))
    for i in eachindex(diffs)
        mu[i] += diffs[i]
    end
    P = rho*R*c.T*Z
    slope = R*c.T*(Z + eta*(a.d + eta*a.dd))
    return (; rho, eta, P, Z, a=a.v, mu, slope)
end

function _stationary(c, lo, hi)
    flo = _pressure_eta(lo, c).slope
    for unused in 1:75
        mid = (lo + hi)/2.0
        fm = _pressure_eta(mid, c).slope
        isfinite(fm) || return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
        hi - lo <= 4.0e-15 && break
    end
    return (lo + hi)/2.0
end

# Locate monotone intervals before inverting pressure. This retains
# metastable liquid/vapor branches without following unstable roots.
function _branches(c)
    top = ETA_MAX*(1.0 - 1.0e-10)
    grid = vcat([0.0], 10.0 .^ collect(range(-14.0, log10(0.025), length=100)),
                collect(range(0.025, top, length=769)))
    sort!(grid)
    unique!(grid)
    cuts = [0.0]
    left = grid[1]
    dl = _pressure_eta(left, c).slope
    for right in grid[2:end]
        dr = _pressure_eta(right, c).slope
        if isfinite(dl) && isfinite(dr) && signbit(dl) != signbit(dr)
            e = _stationary(c, left, right)
            e - cuts[end] > 1.0e-11 && push!(cuts, e)
        end
        left = right
        dl = dr
    end
    push!(cuts, top)
    return cuts
end

function _pressure_root(c, P, lo, hi)
    tol = max(1.0e-12, 1.0e-11*P)
    fl = _pressure_eta(lo, c).P - P
    fh = _pressure_eta(hi, c).P - P
    abs(fl) <= tol && return lo
    abs(fh) <= tol && return hi
    signbit(fl) != signbit(fh) || return NaN
    v = (lo + hi)/2.0
    for unused in 1:120
        s = _pressure_eta(v, c)
        f = s.P - P
        isfinite(f) || return NaN
        abs(f) <= tol && return v
        if signbit(f) == signbit(fl)
            lo = v
            fl = f
        else
            hi = v
        end
        nv = v - f/s.slope
        if !(isfinite(nv) && lo < nv < hi)
            nv = (lo + hi)/2.0
        end
        if nv == v || hi - lo <= 8.0*eps(max(abs(v), 1.0e-12))
            return (lo + hi)/2.0
        end
        v = nv
    end
    return v
end

function _roots(c, P, cuts=_branches(c))
    roots = Float64[]
    for i in 1:(length(cuts)-1)
        lo, hi = cuts[i], cuts[i+1]
        mid = (lo + hi)/2.0
        sm = _pressure_eta(mid, c)
        (isfinite(sm.slope) && sm.slope > 0.0) || continue
        pl = _pressure_eta(lo, c).P
        ph = _pressure_eta(hi, c).P
        (isfinite(pl) && isfinite(ph) && pl <= P <= ph) || continue
        eta = _pressure_root(c, P, lo, hi)
        (isfinite(eta) && eta > 0.0) || continue
        s = _pressure_eta(eta, c)
        if isfinite(s.P) && s.Z > 0.0 && s.slope > 0.0 &&
           abs(s.P - P) <= max(1.0e-6, 2.0e-8*P)
            if isempty(roots) || abs(eta - roots[end]) > 1.0e-8*max(eta, 1.0e-10)
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_TP_J_mol_K=NaN,
            Sres_TV_J_mol_K=NaN, Gres_J_mol=NaN, Ures_J_mol=NaN,
            phi=fill(NaN, n), lnphi=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at prescribed molar density, including the
zero-density limit. Pressure may be negative on a mathematical isotherm.
All external units are SI except sigma_A (angstrom).
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _prepare(T, xx, p)
    eta = rho*NUMBER_DENSITY_FACTOR*c.q[4]
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction exceeds close packing"))
    s = _pressure_eta(eta, c)
    ok = all(isfinite, (s.P, s.Z, s.a, s.slope))
    return (P_Pa=s.P, Z=s.Z, Ares_J_mol=R*T*s.a, eta=eta,
            dP_drho_molar=s.slope*NUMBER_DENSITY_FACTOR*c.q[4],
            mechanically_stable=s.slope > 0.0,
            converged=ok, message=ok ? "evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Invert pressure on the requested mechanically stable branch. "vapor" and
"liquid" select the lowest and highest density roots; "stable" minimizes
homogeneous molar Gibbs energy over these roots.

Sres_J_mol_K uses the supplied public table's same-(T,rho) ideal-gas
reference. Sres_TP_J_mol_K additionally supplies the Appendix A.48
same-(T,P) residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mass = _masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ctx = _context(T, xx, p)
    roots = _roots(ctx.c, P)
    isempty(roots) && return _state_failure(length(xx), "no stable density root found")
    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        scores = [begin
            s = _pressure_eta(e, ctx.c)
            s.a + s.Z - 1.0 - log(s.Z)
        end for e in roots]
        roots[argmin(scores)]
    end
    rho = eta/(NUMBER_DENSITY_FACTOR*ctx.c.q[4])
    s = _chemical(rho, ctx)
    tc = _prepare(Jet(T, 1.0, 0.0), xx, p)
    at = _helm(rho*NUMBER_DENSITY_FACTOR*tc.q[4], tc).d
    zr = s.Z - 1.0
    lnphi = s.mu .- log(s.Z)
    ares = R*T*s.a
    ures = -R*T^2*at
    hres = ures + R*T*zr
    stv = R*(-T*at - s.a)
    stp = stv + R*log(s.Z)
    gres = R*T*(s.a + zr - log(s.Z))
    ok = all(isfinite, (rho, s.Z, ares, hres, stv, stp, gres)) &&
         all(isfinite, lnphi) && abs(s.P - P) <= max(1.0e-6, 2.0e-8*P)
    return (rho_mol_m3=rho, rho_kg_m3=rho*sum(xx .* mass)/1000.0,
            Z=s.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=stv, Sres_TV_J_mol_K=stv,
            Sres_TP_J_mol_K=stp, Gres_J_mol=gres, Ures_J_mol=ures,
            phi=exp.(lnphi), lnphi=lnphi, P_calculated_Pa=s.P,
            pressure_residual_relative=(s.P-P)/P, eta=eta,
            dP_drho_molar=s.slope, roots_found=length(roots),
            converged=ok, message=ok ? "converged" : "nonfinite or inaccurate state")
end

function _bubble_failure(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# A stable two-component logistic map retains the small mole fraction
# explicitly instead of forming it as 1 minus a rounded number.
function _binary_composition(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0/(1.0+e), e/(1.0+e)]
    else
        e = exp(w)
        return [e/(1.0+e), 1.0/(1.0+e)]
    end
end

# Unknowns are log(rhoL), log(rhoV), and log(y1/y2).
# Residual chemical potentials are referenced to the same density,
# avoiding log(Z) and allowing negative-pressure intermediate iterates.
function _bubble_calc(u, T, x, p, liquid_ctx)
    all(isfinite, u) || return nothing
    (abs(u[1]) < 650.0 && abs(u[2]) < 650.0 && abs(u[3]) < 650.0) ||
        return nothing
    rl, rv = exp(u[1]), exp(u[2])
    y = _binary_composition(u[3])
    vctx = _context(T, y, p)
    el = rl*NUMBER_DENSITY_FACTOR*liquid_ctx.c.q[4]
    ev = rv*NUMBER_DENSITY_FACTOR*vctx.c.q[4]
    (0.0 < el < ETA_MAX && 0.0 < ev < ETA_MAX) || return nothing
    l = _chemical(rl, liquid_ctx)
    v = _chemical(rv, vctx)
    scale = R*T*sqrt(rl)*sqrt(rv)
    r = [(l.P-v.P)/scale,
         log(x[1]) - log(y[1]) + u[1]-u[2] + l.mu[1]-v.mu[1],
         log(x[2]) - log(y[2]) + u[1]-u[2] + l.mu[2]-v.mu[2]]
    all(isfinite, r) || return nothing
    return (; r, l, v, y, vctx)
end

function _bubble_newton(seed, T, x, p, lctx)
    u = copy(seed)
    for iteration in 1:90
        b = _bubble_calc(u, T, x, p, lctx)
        b === nothing && return nothing
        if maximum(abs, b.r) < 2.0e-10
            return (; u, b, iteration)
        end
        J = zeros(3, 3)
        for k in 1:3
            h = 1.0e-5
            up, um = copy(u), copy(u)
            up[k] += h
            um[k] -= h
            bp = _bubble_calc(up, T, x, p, lctx)
            bm = _bubble_calc(um, T, x, p, lctx)
            if bp !== nothing && bm !== nothing
                J[:, k] = (bp.r .- bm.r) ./ (2.0*h)
            elseif bp !== nothing
                J[:, k] = (bp.r .- b.r) ./ h
            elseif bm !== nothing
                J[:, k] = (b.r .- bm.r) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        merit = sum(abs2, b.r)
        accepted = false
        for lambda in (0.0, 1.0e-7, 1.0e-4, 0.01, 1.0, 100.0)
            step = try
                if lambda == 0.0
                    -(J \ b.r)
                else
                    -((transpose(J)*J + lambda*I) \ (transpose(J)*b.r))
                end
            catch err
                if err isa SingularException || err isa PosDefException ||
                   err isa LAPACKException
                    continue
                end
                rethrow()
            end
            all(isfinite, step) || continue
            limiter = max(abs(step[1]), abs(step[2]), abs(step[3])/3.0, 1.0)
            step ./= limiter
            alpha = 1.0
            for unused in 1:24
                trial = u .+ alpha .* step
                # Exclude the homogeneous solution throughout the line search.
                if trial[1] > trial[2] + log1p(1.0e-5)
                    bt = _bubble_calc(trial, T, x, p, lctx)
                    if bt !== nothing && sum(abs2, bt.r) < merit*(1.0 - 1.0e-4*alpha)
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

function _finish_bubble(solution, T, x, p, lctx)
    solution === nothing && return nothing
    b = solution.b
    P = (b.l.P + b.v.P)/2.0
    (isfinite(P) && P > 0.0 && b.l.Z > 0.0 && b.v.Z > 0.0) || return nothing
    (b.l.rho > b.v.rho*(1.0 + 1.0e-4) &&
     b.l.slope > 0.0 && b.v.slope > 0.0) || return nothing
    abs(b.l.P - b.v.P)/P < 1.0e-7 || return nothing
    maximum(abs, b.r[2:3]) < 1.0e-7 || return nothing
    lr = _roots(lctx.c, P)
    vr = _roots(b.vctx.c, P)
    (isempty(lr) || isempty(vr)) && return nothing
    abs(last(lr) - b.l.eta)/b.l.eta < 2.0e-6 || return nothing
    abs(first(vr) - b.v.eta)/b.v.eta < 2.0e-6 || return nothing
    lp = b.l.mu .- log(b.l.Z)
    vp = b.v.mu .- log(b.v.Z)
    return (P_Pa=P, y_vapor=b.y ./ sum(b.y),
            rho_liquid_mol_m3=b.l.rho, rho_vapor_mol_m3=b.v.rho,
            lnphi_liquid=lp, lnphi_vapor=vp,
            phi_liquid=exp.(lp), phi_vapor=exp.(vp),
            fugacity_log_residual=b.r[2:3],
            pressure_residual_relative=abs(b.l.P-b.v.P)/P,
            converged=true, iterations=solution.iteration, message="converged")
end

function _pure_difference(c, cuts, P)
    roots = _roots(c, P, cuts)
    length(roots) >= 2 || return nothing
    el, ev = last(roots), first(roots)
    el > ev*(1.0 + 1.0e-4) || return nothing
    l, v = _pressure_eta(el, c), _pressure_eta(ev, c)
    delta = l.a + l.Z - 1.0 - log(l.Z) -
            (v.a + v.Z - 1.0 - log(v.Z))
    return (; delta, el, ev)
end

function _pure_bubble(T, x, p, active)
    pp = Parameters([p.m[active]], [p.sigma[active]], [p.epsilon[active]],
                    zeros(1, 1))
    c = _prepare(T, [1.0], pp)
    cuts = _branches(c)
    length(cuts) >= 4 || return _bubble_failure(length(x),
        "no distinct pure-fluid liquid and vapor branches at this temperature")
    scale = R*T/(NUMBER_DENSITY_FACTOR*c.q[4])
    pressures = scale .* (10.0 .^ collect(range(-14.0, 0.0, length=130)))
    # Add points inside every pair of spinodal pressures, including
    # narrow coexistence windows near the critical temperature.
    extrema = [_pressure_eta(e, c).P for e in cuts[2:end-1]]
    for a in extrema, b in extrema
        low, high = max(min(a, b), scale*1.0e-14), max(a, b)
        if high > low
            push!(pressures, low + (high-low)*1.0e-8)
            push!(pressures, (low+high)/2.0)
            push!(pressures, high - (high-low)*1.0e-8)
        end
    end
    sort!(pressures)
    unique!(pressures)
    previous = nothing
    for P in pressures
        P > 0.0 || continue
        d = _pure_difference(c, cuts, P)
        d === nothing && continue
        if abs(d.delta) < 1.0e-10
            factor = NUMBER_DENSITY_FACTOR*c.q[4]
            return (P_Pa=P, y_vapor=copy(x),
                    rho_liquid_mol_m3=d.el/factor, rho_vapor_mol_m3=d.ev/factor,
                    converged=true, message="pure-fluid saturation")
        end
        if previous !== nothing && signbit(d.delta) != signbit(previous.d.delta)
            lo, hi = previous.P, P
            flo = previous.d.delta
            for iteration in 1:100
                mid = exp((log(lo) + log(hi))/2.0)
                dm = _pure_difference(c, cuts, mid)
                dm === nothing && break
                if abs(dm.delta) < 1.0e-10 || (hi-lo)/mid < 1.0e-11
                    factor = NUMBER_DENSITY_FACTOR*c.q[4]
                    return (P_Pa=mid, y_vapor=copy(x),
                            rho_liquid_mol_m3=dm.el/factor,
                            rho_vapor_mol_m3=dm.ev/factor,
                            converged=true, iterations=iteration,
                            message="pure-fluid saturation")
                end
                if signbit(dm.delta) == signbit(flo)
                    lo = mid
                    flo = dm.delta
                else
                    hi = mid
                end
            end
        end
        previous = (; P, d)
    end
    return _bubble_failure(length(x), "pure-fluid coexistence was not bracketed")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a binary isothermal bubble point by equality of pressures and both
component chemical potentials. Positive densities and normalized vapor
composition are enforced. Pure fluids and pure endpoints are also accepted.
No fitted critical-property estimate or component-name lookup is used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    length(x) in (1, 2) || throw(ArgumentError("bubble_point supports one or two components"))
    active = findall(t -> t > 0.0, x)
    length(active) == 1 && return _pure_bubble(T, x, p, first(active))
    lctx = _context(T, x, p)
    c = lctx.c
    cuts = _branches(c)
    scale = R*T/(NUMBER_DENSITY_FACTOR*c.q[4])
    pressures = scale .* (10.0 .^ collect(range(-6.0, -0.25, length=18)))
    for e in cuts[2:end-1]
        ps = _pressure_eta(e, c).P
        if isfinite(ps) && ps > 0.0
            append!(pressures, [0.99*ps, 1.01*ps])
        end
    end
    sort!(pressures)
    etas = Float64[]
    for P in pressures
        roots = _roots(c, P, cuts)
        isempty(roots) && continue
        e = last(roots)
        e >= 0.06 || continue
        all(v -> abs(e-v) > 5.0e-4, etas) && push!(etas, e)
    end
    # Generic density starts also cover liquid compositions whose
    # high-density branch has a positive minimum pressure.
    append!(etas, [0.35, 0.45, 0.25, 0.55, 0.15, 0.65])
    for eta in etas
        rl = eta/(NUMBER_DENSITY_FACTOR*c.q[4])
        l = _chemical(rl, lctx)
        all(isfinite, l.mu) || continue
        logs = [log(x[i]) + log(rl) + l.mu[i] for i in 1:2]
        shift = maximum(logs)
        logrv = shift + log(sum(exp.(logs .- shift)))
        isfinite(logrv) || continue
        rv = exp(clamp(logrv, log(rl)-32.0, log(rl)+2.0))
        rv = clamp(rv, rl*1.0e-14, rl*0.65)
        w = clamp(logs[1]-logs[2], -100.0, 100.0)
        seed = [log(rl), log(rv), w]
        solution = _bubble_newton(seed, T, x, p, lctx)
        result = _finish_bubble(solution, T, x, p, lctx)
        result !== nothing && return result
    end
    # Composition restarts address highly nonideal mixtures for which
    # the infinite-dilution vapor estimate is a poor initial direction.
    for eta in (0.25, 0.40, 0.55), y1 in (0.05, 0.5, 0.95)
        rl = eta/(NUMBER_DENSITY_FACTOR*c.q[4])
        for ratio in (0.02, 0.2)
            seed = [log(rl), log(rl*ratio), log(y1/(1.0-y1))]
            solution = _bubble_newton(seed, T, x, p, lctx)
            result = _finish_bubble(solution, T, x, p, lctx)
            result !== nothing && return result
        end
    end
    return _bubble_failure(2,
        "no distinct mechanically stable vapor-liquid solution found; the temperature may be above the coexistence region")
end

end