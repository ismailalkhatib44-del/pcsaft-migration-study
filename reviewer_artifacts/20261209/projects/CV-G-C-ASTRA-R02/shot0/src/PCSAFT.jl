module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, CalculationError

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_CONVERSION = NA * 1.0e-30
const ETA_MAX = Float64(pi / (3 * sqrt(2.0))) * (1 - 1.0e-10)

struct CalculationError <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

# A scalar second-order differentiation type. All derivatives used in
# homogeneous properties follow from the same residual Helmholtz energy.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Base.zero(::Type{Jet}) = Jet(0.0, 0.0, 0.0)
Base.zero(::Jet) = zero(Jet)
Base.one(::Type{Jet}) = Jet(1.0, 0.0, 0.0)
Base.one(::Jet) = one(Jet)

Base.:+(a::Jet, b::Jet) = Jet(a.v+b.v, a.d+b.d, a.dd+b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v+b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b+a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = Jet(a.v-b.v, a.d-b.d, a.dd-b.dd)
Base.:-(a::Jet, b::Real) = Jet(a.v-b, a.d, a.dd)
Base.:-(a::Real, b::Jet) = Jet(a-b.v, -b.d, -b.dd)

Base.:*(a::Jet, b::Jet) =
    Jet(a.v*b.v, a.d*b.v+a.v*b.d,
        a.dd*b.v+2*a.d*b.d+a.v*b.dd)
Base.:*(a::Jet, b::Real) = Jet(a.v*b, a.d*b, a.dd*b)
Base.:*(a::Real, b::Jet) = b*a

function Base.inv(a::Jet)
    u = inv(a.v)
    Jet(u, -a.d*u^2, 2*a.d^2*u^3-a.dd*u^2)
end
Base.:/(a::Jet, b::Jet) = a*inv(b)
Base.:/(a::Jet, b::Real) = a*inv(b)
Base.:/(a::Real, b::Jet) = a*inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(Jet)
    n < 0 && return inv(a)^(-n)
    result = a
    for i in 2:n
        result = result*a
    end
    result
end

function Base.exp(a::Jet)
    v = exp(a.v)
    Jet(v, v*a.d, v*(a.dd+a.d^2))
end
function Base.log(a::Jet)
    u = inv(a.v)
    Jet(log(a.v), a.d*u, a.dd*u-a.d^2*u^2)
end
function Base.log1p(a::Jet)
    u = inv(1+a.v)
    Jet(log1p(a.v), a.d*u, a.dd*u-a.d^2*u^2)
end

# Gross source coefficients, retaining the supplied precision. The factors
# in B are intentional: the source tabulates the integrated coefficients.
const A = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)
const B = (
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

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    a
end

function _positive(v, name)
    a = Float64(v)
    (isfinite(a) && a > 0) ||
        throw(ArgumentError("$name must be finite and positive"))
    a
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    all(v -> v >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0 && isapprox(sx, 1.0; atol=1e-10, rtol=1e-8)) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(v -> v > 0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v >= 0, ee) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i,i]) <= 1e-14 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i,i] = 0.0
        for j in 1:i-1
            isapprox(kk[i,j], kk[j,i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i,j]+kk[j,i])/2
            kk[i,j] = v
            kk[j,i] = v
        end
    end
    xx, Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    a = _vector(mass, "molar_mass_g_mol")
    length(a) == n || throw(DimensionMismatch("incorrect molar mass vector length"))
    all(v -> v > 0, a) || throw(ArgumentError("molar masses must be positive"))
    a
end

# x need not sum to one inside this function: composition derivatives are
# unconstrained derivatives as required by Appendix A.33.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i]*(1-0.12*exp(-3*p.epsilon[i]/T)) for i in 1:n]
    M0 = x[1]*p.m[1]
    M1 = M0*d[1]
    M2 = M0*d[1]^2
    M3 = M0*d[1]^3
    for i in 2:n
        v = x[i]*p.m[i]
        M0 += v
        M1 += v*d[i]
        M2 += v*d[i]^2
        M3 += v*d[i]^3
    end
    q = 1-1/M0
    q2 = q*(1-2/M0)
    aa = [row[1]+q*row[2]+q2*row[3] for row in A]
    bb = [row[1]+q*row[2]+q2*row[3] for row in B]
    order1 = zero(M0+T)
    order2 = zero(M0+T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i]+p.sigma[j])/2
        eij = sqrt(p.epsilon[i])*sqrt(p.epsilon[j])*(1-p.kij[i,j])
        u = eij/T
        w = x[i]*x[j]*p.m[i]*p.m[j]*sij^3
        order1 += w*u
        order2 += w*u^2
    end
    (x=x, m=p.m, d=d, mbar=M0,
     r0=M0/M3, r1=M1/M3, r2=M2/M3,
     c3=(pi/6)*M3, aa=aa, bb=bb,
     order1=order1, order2=order2)
end

function _poly(coefficients, eta)
    v = coefficients[7]
    for i in 6:-1:1
        v = v*eta+coefficients[i]
    end
    v
end

# Dimensionless molar residual Helmholtz energy Ares/(RT).
# Moment ratios remove the apparent singularities at zero density.
function _energy(eta, c)
    w = 1-eta
    hsr = c.r2^3/c.r0
    ahs = 3*eta*c.r1*c.r2/(c.r0*w) +
          eta*hsr/w^2 + (hsr-1)*log1p(-eta)
    ahc = c.mbar*ahs
    for i in eachindex(c.x)
        h = c.d[i]/2
        gm1 = eta/w + 3*h*eta*c.r2/w^2 +
              2*(h*eta*c.r2)^2/w^3
        ahc += c.x[i]*(1-c.m[i])*log1p(gm1)
    end
    I1 = _poly(c.aa, eta)
    I2 = _poly(c.bb, eta)
    # Corrected Eq. A.11: the complete expression is inverted.
    C1 = inv(1+c.mbar*(8*eta-2*eta^2)/w^4 +
             (1-c.mbar)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/
             (w*(2-eta))^2)
    rho_number = eta/c.c3
    adisp = -2*pi*rho_number*I1*c.order1 -
            pi*rho_number*c.mbar*C1*I2*c.order2
    ahc+adisp
end

_scale(T, c) = R*T/(NUMBER_DENSITY_CONVERSION*c.c3)

function _p_eta(T, eta::Float64, c)
    f = _energy(Jet(eta, 1.0, 0.0), c)
    Z = 1+eta*f.d
    scale = _scale(T, c)
    P = scale*eta*Z
    dp = scale*(1+2*eta*f.d+eta^2*f.dd)
    (eta=eta, rho=eta/(NUMBER_DENSITY_CONVERSION*c.c3),
     P=P, Z=Z, a=f.v, dp=dp)
end

function _chemical(T, q, x, p, c)
    n = length(x)
    ax = zeros(n)
    rho_number = q.eta/c.c3
    for k in 1:n
        xj = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        cj = _context(T, xj, p)
        ax[k] = _energy(rho_number*cj.c3, cj).d
    end
    weighted = sum(x .* ax)
    mu = [q.a+q.Z-1+ax[i]-weighted for i in 1:n]
    mu
end

function _phase_data(T, q, x, p, c)
    q.Z > 0 || throw(CalculationError("nonpositive Z at a pressure root"))
    mu = _chemical(T, q, x, p, c)
    merge(q, (mu=mu, lnphi=mu .- log(q.Z)))
end

function _golden_extremum(T, c, left, right, direction)
    g = (sqrt(5.0)-1)/2
    u = right-g*(right-left)
    v = left+g*(right-left)
    fu = direction*_p_eta(T, u, c).dp
    fv = direction*_p_eta(T, v, c).dp
    for iteration in 1:52
        right-left < 2e-13 && break
        if fu < fv
            right = v
            v = u
            fv = fu
            u = right-g*(right-left)
            fu = direction*_p_eta(T, u, c).dp
        else
            left = u
            u = v
            fu = fv
            v = left+g*(right-left)
            fv = direction*_p_eta(T, v, c).dp
        end
    end
    (left+right)/2
end

function _spinodal(T, c, left, right, fl)
    for iteration in 1:64
        mid = (left+right)/2
        fm = _p_eta(T, mid, c).dp
        if fm == 0 || right-left < 2e-14
            return mid
        end
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    (left+right)/2
end

# Locate monotone pressure intervals, with additional minimization of the
# pressure slope to resolve a narrow spinodal pair near a critical point.
function _landscape(T, c; ngrid=384)
    grid = sort!(unique!(vcat(
        collect(range(0.0, ETA_MAX; length=ngrid+1)),
        exp.(range(log(1e-14), log(0.02); length=55)))))
    slopes = [_p_eta(T, e, c).dp for e in grid]
    extra = Float64[]
    significant = 1e-10*_scale(T, c)
    for i in 2:length(grid)-1
        a, b, d = slopes[i-1], slopes[i], slopes[i+1]
        if b < a && b < d && max(a-b, d-b) > significant
            push!(extra, _golden_extremum(T, c, grid[i-1], grid[i+1], 1.0))
        elseif b > a && b > d && max(b-a, b-d) > significant
            push!(extra, _golden_extremum(T, c, grid[i-1], grid[i+1], -1.0))
        end
    end
    append!(grid, extra)
    sort!(grid)
    unique!(grid)
    bounds = Float64[0.0]
    previous = _p_eta(T, grid[1], c).dp
    for i in 2:length(grid)
        current = _p_eta(T, grid[i], c).dp
        if isfinite(previous) && isfinite(current)
            if previous*current < 0
                e = _spinodal(T, c, grid[i-1], grid[i], previous)
                e-bounds[end] > 1e-12 && push!(bounds, e)
            elseif current == 0 && grid[i]-bounds[end] > 1e-12
                push!(bounds, grid[i])
            end
        end
        previous = current
    end
    ETA_MAX-bounds[end] > 1e-12 && push!(bounds, ETA_MAX)
    bounds
end

function _root_interval(T, P, c, left, right)
    eta = left == 0.0 ? min(P/_scale(T,c), (left+right)/2) :
                           (left+right)/2
    eta = clamp(eta, nextfloat(left), prevfloat(right))
    tolerance = max(1e-7, 2e-11*P)
    best = _p_eta(T, eta, c)
    for iteration in 1:110
        q = _p_eta(T, eta, c)
        f = q.P-P
        if abs(f) < abs(best.P-P)
            best = q
        end
        abs(f) <= tolerance && return q
        if f > 0
            right = eta
        else
            left = eta
        end
        candidate = q.dp > 0 ? eta-f/q.dp : NaN
        if !isfinite(candidate) || !(left < candidate < right)
            candidate = (left+right)/2
        end
        if candidate == eta || candidate == left || candidate == right
            break
        end
        eta = candidate
    end
    abs(best.P-P) <= max(1e-5, 1e-9*P) ? best : nothing
end

function _roots(T, P, c, bounds)
    roots = NamedTuple[]
    for i in 1:length(bounds)-1
        left, right = bounds[i], bounds[i+1]
        _p_eta(T, (left+right)/2, c).dp > 0 || continue
        pl = _p_eta(T, left, c).P
        pr = _p_eta(T, right, c).P
        pl <= P <= pr || continue
        q = _root_interval(T, P, c, left, right)
        if q !== nothing && q.dp > 0 && q.Z > 0
            if isempty(roots) || abs(q.eta-roots[end].eta) > 1e-12
                push!(roots, q)
            end
        end
    end
    roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Density zero is
accepted and returns the ideal-gas limit. Negative pressures and negative
pressure slopes are returned as EOS results, with a mechanical-stability flag.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xx, p)
    eta = rho*NUMBER_DENSITY_CONVERSION*c.c3
    0 <= eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the permitted packing fraction"))
    q = _p_eta(T, eta, c)
    all(isfinite, (q.P, q.Z, q.a, q.dp)) ||
        throw(CalculationError("nonfinite equation-of-state evaluation"))
    (P_Pa=q.P, Z=q.Z, Ares_J_mol=R*T*q.a,
     converged=true, eta=eta, mechanically_stable=q.dp > 0,
     dP_drho=q.dp*NUMBER_DENSITY_CONVERSION*c.c3)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density, highest-density, or minimum-Gibbs homogeneous
mechanically stable root for phase "vapor", "liquid", or "stable".

Sres_J_mol_K uses the fixed-density ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K additionally supplies the fixed-pressure
reference of Gross and Sadowski Eq. A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xx))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, p)
    roots = _roots(T, P, c, _landscape(T, c))
    isempty(roots) &&
        throw(CalculationError("no converged mechanically stable density root"))
    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        argmin([q.a+q.Z-1-log(q.Z) for q in roots])
    end
    q = roots[index]
    data = _phase_data(T, q, xx, p, c)
    tj = Jet(T, 1.0, 0.0)
    ct = _context(tj, xx, p)
    rho_number = q.eta/c.c3
    at = _energy(rho_number*ct.c3, ct).d
    ares = R*T*q.a
    hres = R*T*(-T*at+q.Z-1)
    sres_rho = R*(-T*at-q.a)
    sres_tp = sres_rho+R*log(q.Z)
    gres = R*T*(q.a+q.Z-1-log(q.Z))
    all(isfinite, (ares, hres, sres_rho, sres_tp, gres)) &&
        all(isfinite, data.lnphi) ||
        throw(CalculationError("nonfinite thermodynamic property"))
    (rho_mol_m3=q.rho, rho_kg_m3=q.rho*sum(xx .* mass)/1000,
     Z=q.Z, Ares_J_mol=ares, Hres_J_mol=hres,
     Sres_J_mol_K=sres_rho, Sres_TP_J_mol_K=sres_tp,
     Gres_J_mol=gres, lnphi=data.lnphi, converged=true,
     P_Pa=q.P, pressure_residual_Pa=q.P-P, eta=q.eta,
     mechanically_stable=true, root_count=length(roots),
     phase=ph, entropy_reference="T,rho")
end

_logadd(a, b) = max(a,b)+log1p(exp(-abs(a-b)))

function _composition(t)
    if t >= 0
        u = exp(-t)
        return [1/(1+u), u/(1+u)]
    else
        u = exp(t)
        return [u/(1+u), 1/(1+u)]
    end
end

function _coexistence_trial(T, P, c, bounds)
    roots = _roots(T, P, c, bounds)
    length(roots) >= 2 || return nothing
    v, l = roots[1], roots[end]
    l.rho > v.rho*(1+1e-6) || return nothing
    gv = v.a+v.Z-1-log(v.Z)
    gl = l.a+l.Z-1-log(l.Z)
    (P=P, F=gl-gv, L=l, V=v)
end

# Pure-fluid coexistence is also used to initialize binary bubble calculations.
# No critical-property correlations or substance tables are required.
function _saturation(T, c, bounds)
    length(bounds) >= 4 || return nothing
    extrema_pressures = [_p_eta(T, e, c).P for e in bounds[2:end-1]]
    positive = filter(v -> isfinite(v) && v > 0, extrema_pressures)
    isempty(positive) && return nothing
    upper = maximum(positive)*(1-1e-9)
    lower = max(_scale(T,c)*1e-13, 1e-8)
    lower < upper || return nothing
    pressures = collect(exp.(range(log(lower), log(upper); length=100)))
    for v in positive
        v*(1+1e-8) < upper && push!(pressures, v*(1+1e-8))
        v*(1-1e-8) > lower && push!(pressures, v*(1-1e-8))
    end
    sort!(pressures)
    unique!(pressures)
    previous = nothing
    for P in pressures
        q = _coexistence_trial(T, P, c, bounds)
        q === nothing && continue
        abs(q.F) < 1e-10 && return q
        if previous !== nothing && signbit(previous.F) != signbit(q.F)
            left, right = previous, q
            for iteration in 1:95
                pmid = sqrt(left.P)*sqrt(right.P)
                mid = _coexistence_trial(T, pmid, c, bounds)
                mid === nothing && return nothing
                abs(mid.F) < 2e-10 && return mid
                if signbit(mid.F) == signbit(left.F)
                    left = mid
                else
                    right = mid
                end
                if log(right.P/left.P) < 2e-11
                    return abs(left.F) < abs(right.F) ? left : right
                end
            end
            return nothing
        end
        previous = q
    end
    nothing
end

function _vapor_data(T, P, y, p)
    c = _context(T, y, p)
    roots = _roots(T, P, c, _landscape(T, c; ngrid=128))
    isempty(roots) && return nothing
    _phase_data(T, roots[1], y, p, c)
end

# At a fixed pressure, find a stationary vapor tangent-plane distance.
# Logarithmic composition coordinates preserve trace mole fractions.
function _vapor_stationary(T, P, x, p, liquid, initial)
    t = clamp(initial, -650.0, 650.0)
    previous_t = NaN
    previous_g = NaN
    for iteration in 1:70
        y = _composition(t)
        vapor = _vapor_data(T, P, y, p)
        vapor === nothing && return nothing
        w1 = log(x[1])+liquid.lnphi[1]-vapor.lnphi[1]
        w2 = log(x[2])+liquid.lnphi[2]-vapor.lnphi[2]
        target = w1-w2
        g = t-target
        if abs(g) < 3e-9
            liquid.rho > vapor.rho*(1+1e-5) || return nothing
            return (P=P, F=_logadd(w1,w2), y=y,
                    L=liquid, V=vapor, t=t)
        end
        step = -0.7*g
        if isfinite(previous_g) && t != previous_t
            slope = (g-previous_g)/(t-previous_t)
            if isfinite(slope) && slope > 0.05
                step = -g/slope
            end
        end
        step = clamp(step, -5.0, 5.0)
        if isfinite(previous_g) && abs(g) > 2*abs(previous_g)
            step *= 0.5
        end
        previous_t, previous_g = t, g
        t = clamp(t+step, -650.0, 650.0)
    end
    nothing
end

function _bubble_trial(T, P, x, p, c, bounds, seed)
    roots = _roots(T, P, c, bounds)
    isempty(roots) && return nothing
    liquid = _phase_data(T, roots[end], x, p, c)
    tx = log(x[1])-log(x[2])
    starts = Float64[seed, tx+8, tx-8, tx]
    best = nothing
    used = Float64[]
    for start in starts
        any(v -> abs(v-start) < 1e-5, used) && continue
        push!(used, start)
        trial = _vapor_stationary(T, P, x, p, liquid, start)
        trial === nothing && continue
        # F is minus the stationary tangent-plane distance; choose the
        # most favorable distinct vapor candidate found.
        if best === nothing || trial.F > best.F
            best = trial
        end
    end
    best
end

function _refine_bubble(T, x, p, c, bounds, left, right)
    for iteration in 1:85
        pmid = sqrt(left.P)*sqrt(right.P)
        seed = (left.t+right.t)/2
        mid = _bubble_trial(T, pmid, x, p, c, bounds, seed)
        mid === nothing && return nothing
        abs(mid.F) < 1e-9 && return mid
        if signbit(mid.F) == signbit(left.F)
            left = mid
        else
            right = mid
        end
        if log(right.P/left.P) < 2e-10
            best = abs(left.F) < abs(right.F) ? left : right
            return abs(best.F) < 1e-7 ? best : nothing
        end
    end
    nothing
end

function _search_bubble(T, x, p, c, bounds, pressures, seed, cache)
    previous = nothing
    continuation = seed
    for P in sort!(unique!(pressures))
        (isfinite(P) && P > 0) || continue
        trial = if haskey(cache, P)
            cache[P]
        else
            value = _bubble_trial(T, P, x, p, c, bounds, continuation)
            cache[P] = value
            value
        end
        trial === nothing && continue
        continuation = trial.t
        abs(trial.F) < 1e-9 && return trial
        if previous !== nothing && signbit(previous.F) != signbit(trial.F)
            result = _refine_bubble(T, x, p, c, bounds, previous, trial)
            result !== nothing && return result
        end
        previous = trial
    end
    nothing
end

function _bubble_failure(message)
    (P_Pa=NaN, y_vapor=fill(NaN,2),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

function _bubble_output(T, x, p, c, result)
    P = result.P
    y = result.y ./ sum(result.y)
    liquid = _phase_data(T, result.L, x, p, c)
    cv = _context(T, y, p)
    vapor = _phase_data(T, result.V, y, p, cv)
    residual = 0.0
    for i in 1:2
        if x[i] > 0
            y[i] > 0 || return _bubble_failure("vanishing vapor mole fraction")
            r = log(x[i])+liquid.lnphi[i]-log(y[i])-vapor.lnphi[i]
            residual = max(residual, abs(r))
        elseif y[i] != 0
            return _bubble_failure("inconsistent endpoint composition")
        end
    end
    perr = max(abs(liquid.P-P), abs(vapor.P-P))
    valid = residual < 2e-7 &&
            perr < max(2e-5, 2e-8*P) &&
            liquid.rho > vapor.rho*(1+1e-6)
    valid || return _bubble_failure("coexistence verification failed")
    (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=liquid.rho,
     rho_vapor_mol_m3=vapor.rho, converged=true,
     lnphi_liquid=liquid.lnphi, lnphi_vapor=vapor.lnphi,
     max_log_fugacity_residual=residual, pressure_residual_Pa=perr)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid bubble calculation. A successful result
has distinct density roots, normalized vapor composition, equal pressures,
and verified component fugacities. Failure returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    c = _context(T, x, p)
    bounds = _landscape(T, c)

    identical = p.m[1] == p.m[2] &&
                p.sigma[1] == p.sigma[2] &&
                p.epsilon[1] == p.epsilon[2] && p.kij[1,2] == 0
    if any(iszero, x) || identical
        sat = _saturation(T, c, bounds)
        sat === nothing &&
            return _bubble_failure("no distinct subcritical coexistence found")
        return _bubble_output(T, x, p, c, merge(sat, (y=copy(x),)))
    end

    estimates = zeros(2)
    for i in 1:2
        pp = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1,1))
        cp = _context(T, [1.0], pp)
        bp = _landscape(T, cp)
        sat = _saturation(T, cp, bp)
        estimates[i] = sat === nothing ? 0.1*_scale(T, cp) : sat.P
    end
    guess = sum(x .* estimates)
    seed = log(x[1])+log(estimates[1])-log(x[2])-log(estimates[2])
    cache = Dict{Float64,Any}()

    local_pressures = guess .* exp.(range(-4.0, 4.0; length=33))
    for e in bounds[2:end-1]
        pe = _p_eta(T, e, c).P
        if pe > 0
            push!(local_pressures, pe*(1+1e-7))
            push!(local_pressures, pe*(1-1e-7))
        end
    end
    result = _search_bubble(T, x, p, c, bounds, local_pressures, seed, cache)
    if result === nothing
        scale = _scale(T, c)
        lower = max(1e-7, scale*1e-12)
        upper = 4*scale
        global_pressures = collect(exp.(range(log(lower), log(upper); length=90)))
        append!(global_pressures, local_pressures)
        result = _search_bubble(T, x, p, c, bounds,
                                global_pressures, seed, cache)
    end
    result === nothing &&
        return _bubble_failure("no verified distinct vapor-liquid bubble point found")
    _bubble_output(T, x, p, c, result)
end

end