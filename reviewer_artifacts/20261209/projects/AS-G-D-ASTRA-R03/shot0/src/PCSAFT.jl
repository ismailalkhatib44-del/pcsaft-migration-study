module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const NUMBER_PER_MOLAR_DENSITY = NA * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross's full-precision constants. Rows correspond to powers eta^0:eta^6.
const ACOEF = [
     0.91056314451539  -0.30840169182720  -0.09061483509767;
     0.63612814494991   0.18605311591713   0.45278428063920;
     2.68613478913903  -2.50300472586548   0.59627007280101;
   -26.5473624914884   21.4197936296668   -1.72418291311787;
    97.7592087835073  -65.2558853303492   -4.13021125311661;
  -159.591540865600    83.3186804808856   13.7766318697211;
    91.2977740839123  -33.7469229297323   -8.67284703679646
]

# The integer multipliers in the supplied Fortran are part of the constants.
const BCOEF = [
    0.72409469413165       -0.57554980753450        0.09768831158356;
    (2*1.11913959304690)   (2*0.34975477607218)    (-2*0.12787874908050);
    (-3*1.33419498282114)  (3*1.29752244631769)    (-3*3.05195205099107);
    (-4*5.25089420371162)  (-4*4.30386791194303)   (4*5.16051899359931);
    (5*5.37112827253230)   (5*38.5344528930499)    (-5*7.76088601041257);
    (6*34.4252230677698)   (-6*26.9710769414608)   (6*15.6044623461691);
    (-7*50.8003365888685)  (-7*23.6010990650801)   (-7*4.23812936930675)
]

# A scalar carrying value, first derivative, and actual second derivative.
# This is internal differentiation of the equations, not numerical differencing.
struct D2 <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Base.zero(::Type{D2}) = D2(0.0, 0.0, 0.0)
Base.zero(::D2) = zero(D2)
Base.one(::Type{D2}) = D2(1.0, 0.0, 0.0)
Base.one(::D2) = one(D2)

Base.:+(a::D2, b::D2) = D2(a.v+b.v, a.d+b.d, a.dd+b.dd)
Base.:+(a::D2, b::Real) = D2(a.v+b, a.d, a.dd)
Base.:+(a::Real, b::D2) = b+a
Base.:-(a::D2) = D2(-a.v, -a.d, -a.dd)
Base.:-(a::D2, b::D2) = a+(-b)
Base.:-(a::D2, b::Real) = D2(a.v-b, a.d, a.dd)
Base.:-(a::Real, b::D2) = D2(a-b.v, -b.d, -b.dd)

Base.:*(a::D2, b::D2) = D2(
    a.v*b.v,
    a.d*b.v+a.v*b.d,
    a.dd*b.v+2.0*a.d*b.d+a.v*b.dd
)
Base.:*(a::D2, b::Real) = D2(a.v*b, a.d*b, a.dd*b)
Base.:*(a::Real, b::D2) = b*a

function Base.inv(a::D2)
    v = 1.0/a.v
    return D2(v, -a.d*v^2, 2.0*a.d^2*v^3-a.dd*v^2)
end

Base.:/(a::D2, b::D2) = a*inv(b)
Base.:/(a::D2, b::Real) = D2(a.v/b, a.d/b, a.dd/b)
Base.:/(a::Real, b::D2) = a*inv(b)

function Base.:^(a::D2, n::Integer)
    n == 0 && return one(D2)
    n == 1 && return a
    f1 = n*a.v^(n-1)
    f2 = n*(n-1)*a.v^(n-2)
    return D2(a.v^n, f1*a.d, f2*a.d^2+f1*a.dd)
end

function Base.exp(a::D2)
    v = exp(a.v)
    return D2(v, v*a.d, v*(a.dd+a.d^2))
end

function Base.log(a::D2)
    return D2(log(a.v), a.d/a.v, a.dd/a.v-(a.d/a.v)^2)
end

function Base.log1p(a::D2)
    u = 1.0+a.v
    return D2(log1p(a.v), a.d/u, a.dd/u-(a.d/u)^2)
end

struct PCModel
    n::Int
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function _scalar(v, name)
    q = try
        Float64(v)
    catch
        throw(ArgumentError("$name must be a real scalar"))
    end
    isfinite(q) || throw(ArgumentError("$name must be finite"))
    return q
end

function _positive(v, name)
    q = _scalar(v, name)
    q > 0.0 || throw(ArgumentError("$name must be positive"))
    return q
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    q = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numbers"))
    end
    all(isfinite, q) || throw(ArgumentError("$name must contain finite values"))
    return q
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("parameter vectors must have the same length"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has the wrong dimensions"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i,i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i,i] = 0.0
        for j in 1:i-1
            isapprox(kk[i,j], kk[j,i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5*(kk[i,j]+kk[j,i])
            kk[i,j] = v
            kk[j,i] = v
        end
    end
    s3 = [((ss[i]+ss[j])/2.0)^3 for i in 1:n, j in 1:n]
    energy = [(1.0-kk[i,j])*sqrt(ee[i])*sqrt(ee[j])
              for i in 1:n, j in 1:n]
    return PCModel(n, mm, ss, ee, s3, energy)
end

function _composition(x, n)
    xx = _vector(x, "composition")
    length(xx) == n || throw(ArgumentError("composition has the wrong length"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(xx)
    s > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    abs(s-1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ s
end

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n || throw(ArgumentError("molar masses have the wrong length"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("molar masses must be positive"))
    return mm
end

# No normalization here: independent composition derivatives require the
# off-simplex extension of the Helmholtz equations.
function _prepare(T, x, model::PCModel)
    n = model.n
    d = [model.sigma[i]*(1.0-0.12*exp(-3.0*model.epsilon[i]/T))
         for i in 1:n]
    mb = sum(x[i]*model.m[i] for i in 1:n)
    b = [(pi/6.0)*sum(x[i]*model.m[i]*d[i]^j for i in 1:n)
         for j in 0:3]
    f1 = 1.0-1.0/mb
    f2 = f1*(1.0-2.0/mb)
    aa = [ACOEF[j,1]+f1*ACOEF[j,2]+f2*ACOEF[j,3] for j in 1:7]
    bb = [BCOEF[j,1]+f1*BCOEF[j,2]+f2*BCOEF[j,3] for j in 1:7]
    s1 = zero(T*mb)
    s2 = zero(T*mb)
    for i in 1:n, j in 1:n
        w = x[i]*x[j]*model.m[i]*model.m[j]*model.sigma3[i,j]
        e = model.energy[i,j]/T
        s1 = s1+w*e
        s2 = s2+w*e^2
    end
    return (T=T, x=x, m=model.m, d=d, mb=mb,
            B0=b[1], B1=b[2], B2=b[3], B3=b[4],
            aa=aa, bb=bb, s1=s1, s2=s2)
end

function _poly(c, t)
    v = c[end]
    for j in length(c)-1:-1:1
        v = v*t+c[j]
    end
    return v
end

# Dimensionless residual molar Helmholtz energy Ares/(R*T).
# The moment-ratio form removes all divisions by density.
function _ares(eta, q)
    u = 1.0-eta
    rho = eta/q.B3
    z2 = rho*q.B2
    q1 = q.B1*q.B2/(q.B0*q.B3)
    q2 = q.B2^3/(q.B0*q.B3^2)
    ahs = 3.0*eta*q1/u + eta*q2/u^2 + (q2-1.0)*log1p(-eta)

    chain = zero(eta+q.mb)
    for i in eachindex(q.x)
        halfd = q.d[i]/2.0
        g = 1.0/u + 3.0*halfd*z2/u^2 + 2.0*(halfd*z2)^2/u^3
        chain = chain+q.x[i]*(1.0-q.m[i])*log(g)
    end

    I1 = _poly(q.aa, eta)
    I2 = _poly(q.bb, eta)
    # Reciprocal required by the correction to printed equation A.11.
    C1 = 1.0/(1.0
        + q.mb*(8.0*eta-2.0*eta^2)/u^4
        + (1.0-q.mb)*(20.0*eta-27.0*eta^2+12.0*eta^3-2.0*eta^4)/
          (u*(2.0-eta))^2)
    adisp = -2.0*pi*rho*I1*q.s1-pi*rho*q.mb*C1*I2*q.s2
    return q.mb*ahs+chain+adisp
end

function _point(q, eta::Float64)
    a = _ares(D2(eta, 1.0, 0.0), q)
    Z = 1.0+eta*a.d
    slope = 1.0+2.0*eta*a.d+eta^2*a.dd
    scale = KB*q.T*1.0e30/q.B3
    rho_number = eta/q.B3
    return (eta=eta, a=a.v, Z=Z, P=scale*eta*Z,
            dp=scale*slope, slope=slope,
            rho_number=rho_number,
            rho_mol=rho_number/NUMBER_PER_MOLAR_DENSITY)
end

_point_finite(s) = all(isfinite, (s.a, s.Z, s.P, s.dp, s.rho_mol))
_gred(s) = s.a+s.Z-1.0-log(s.Z)

function _deduplicate(v; tol=2.0e-12)
    sort!(v)
    out = Float64[]
    for a in v
        if isempty(out) || abs(a-out[end]) > tol
            push!(out, a)
        end
    end
    return out
end

function _slope_zero(q, lo, hi)
    flo = _point(q, lo).slope
    flo == 0.0 && return lo
    for iteration in 1:75
        mid = (lo+hi)/2.0
        fm = _point(q, mid).slope
        isfinite(fm) || return mid
        if fm == 0.0 || hi-lo < 3.0e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo+hi)/2.0
end

function _slope_minimum(q, lo, hi)
    r = (sqrt(5.0)-1.0)/2.0
    c = hi-r*(hi-lo)
    d = lo+r*(hi-lo)
    fc = _point(q, c).slope
    fd = _point(q, d).slope
    for iteration in 1:48
        if fc < fd
            hi = d
            d = c
            fd = fc
            c = hi-r*(hi-lo)
            fc = _point(q, c).slope
        else
            lo = c
            c = d
            fc = fd
            d = lo+r*(hi-lo)
            fd = _point(q, d).slope
        end
    end
    return fc < fd ? c : d
end

# Partition the isotherm at mechanical spinodals. Refinement around shallow
# minima helps resolve the narrow negative-slope region near criticality.
function _stationary_points(q)
    grid = sort!(unique!(vcat(
        [0.0],
        exp.(range(log(1.0e-12), log(0.08); length=96)),
        collect(range(1.0e-5, ETA_MAX; length=420))
    )))
    slopes = [_point(q, e).slope for e in grid]
    points = Float64[]
    for j in 1:length(grid)-1
        a, b = slopes[j], slopes[j+1]
        if isfinite(a) && isfinite(b)
            if a == 0.0
                push!(points, grid[j])
            elseif b == 0.0
                push!(points, grid[j+1])
            elseif signbit(a) != signbit(b)
                push!(points, _slope_zero(q, grid[j], grid[j+1]))
            end
        end
    end
    for j in 2:length(grid)-1
        a, b, c = slopes[j-1], slopes[j], slopes[j+1]
        if all(isfinite, (a,b,c)) &&
           0.0 <= b < 0.1 && b < a && b < c
            em = _slope_minimum(q, grid[j-1], grid[j+1])
            sm = _point(q, em).slope
            if isfinite(sm) && sm < 0.0
                a > 0.0 && push!(points, _slope_zero(q, grid[j-1], em))
                c > 0.0 && push!(points, _slope_zero(q, em, grid[j+1]))
            end
        end
    end
    return _deduplicate([e for e in points if 0.0 < e < ETA_MAX])
end

function _pressure_root(q, target, lo, hi)
    flo = _point(q, lo).P-target
    fhi = _point(q, hi).P-target
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    scale = KB*q.T*1.0e30/q.B3
    ideal = target/scale
    e = lo < ideal < hi ? ideal : (lo+hi)/2.0
    best = e
    besterr = Inf
    tolerance = max(1.0e-8, 2.0e-12*target)
    for iteration in 1:120
        s = _point(q, e)
        f = s.P-target
        if isfinite(f) && abs(f) < besterr
            best = e
            besterr = abs(f)
        end
        abs(f) <= tolerance && return e
        if !isfinite(f)
            e = (lo+hi)/2.0
            continue
        end
        if signbit(f) == signbit(flo)
            lo = e
            flo = f
        else
            hi = e
            fhi = f
        end
        enew = e-f/s.dp
        if !isfinite(enew) || !(lo < enew < hi)
            enew = (lo+hi)/2.0
        end
        if enew == e || enew == lo || enew == hi
            return best
        end
        e = enew
    end
    return best
end

function _stable_roots(q, P, stationary=_stationary_points(q))
    boundaries = vcat([0.0], stationary, [ETA_MAX])
    roots = Float64[]
    for j in 1:length(boundaries)-1
        lo, hi = boundaries[j], boundaries[j+1]
        flo = _point(q, lo).P-P
        fhi = _point(q, hi).P-P
        if !all(isfinite, (flo,fhi))
            continue
        end
        if flo == 0.0
            push!(roots, lo)
        end
        if fhi == 0.0
            push!(roots, hi)
        end
        if signbit(flo) != signbit(fhi)
            push!(roots, _pressure_root(q, P, lo, hi))
        end
    end
    accepted = Float64[]
    for e in _deduplicate(roots)
        if 0.0 < e < ETA_MAX
            s = _point(q, e)
            if _point_finite(s) && s.Z > 0.0 && s.slope > 0.0 &&
               abs(s.P-P) <= max(2.0e-5, 1.0e-8*P)
                push!(accepted, e)
            end
        end
    end
    return accepted
end

# mu contains residual chemical potentials divided by RT, with the
# ideal-gas reference at the same temperature and molecular density.
function _chemical(q, model, rho_number)
    s = _point(q, Float64(rho_number*q.B3))
    if model.n == 1
        return merge(s, (mu=[s.a+s.Z-1.0],))
    end
    ax = zeros(model.n)
    for k in 1:model.n
        xd = [D2(q.x[j], j == k ? 1.0 : 0.0, 0.0) for j in 1:model.n]
        qd = _prepare(q.T, xd, model)
        ax[k] = _ares(rho_number*qd.B3, qd).d
    end
    weighted = sum(q.x[k]*ax[k] for k in 1:model.n)
    mu = [s.a+s.Z-1.0+ax[k]-weighted for k in 1:model.n]
    return merge(s, (mu=mu,))
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
            rho_kg_m3=NaN, lnphi=fill(NaN,n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at specified molar density. Density may be zero.
Returns P_Pa, Z, Ares_J_mol, and converged. Negative EOS pressures are retained.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _scalar(rho_mol_m3, "rho_mol_m3")
    rho >= 0.0 || throw(ArgumentError("rho_mol_m3 must be nonnegative"))
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, model.n)
    q = _prepare(T, xx, model)
    eta = rho*NUMBER_PER_MOLAR_DENSITY*q.B3
    0.0 <= eta < ETA_MAX ||
        throw(ArgumentError("density is outside the fluid packing-fraction domain"))
    s = _point(q, Float64(eta))
    a = R*T*s.a
    ok = _point_finite(s) && isfinite(a)
    return (P_Pa=s.P, Z=s.Z, Ares_J_mol=a, converged=ok,
            message=ok ? "ok" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "stable", "vapor", or "liquid". Sres_J_mol_K uses the fixed-density
ideal-gas reference represented by the public rows. Sres_PT_J_mol_K uses
the fixed-pressure reference in Appendix A.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, model.n)
    mass = _masses(molar_mass_g_mol, model.n)
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    q = _prepare(T, xx, model)
    roots = _stable_roots(q, P)
    isempty(roots) &&
        return _failed_state(model.n, "no converged mechanically stable density root")
    eta = if ph == "vapor"
        roots[1]
    elseif ph == "liquid"
        roots[end]
    else
        values = [_gred(_point(q,e)) for e in roots]
        roots[argmin(values)]
    end
    rho_number = eta/q.B3
    s = _chemical(q, model, rho_number)
    qt = _prepare(D2(T,1.0,0.0), xx, model)
    aT = _ares(rho_number*qt.B3, qt).d
    lnphi = s.mu .- log(s.Z)
    Ares = R*T*s.a
    Hres = R*T*(-T*aT+s.Z-1.0)
    Srho = R*(-T*aT-s.a)
    Spt = Srho+R*log(s.Z)
    Gres = R*T*_gred(s)
    rhomass = s.rho_mol*sum(xx .* mass)*1.0e-3
    ok = all(isfinite, (Ares,Hres,Srho,Spt,Gres,rhomass)) &&
         all(isfinite, lnphi) &&
         abs(s.P-P) <= max(2.0e-5,1.0e-8*P)
    return (rho_mol_m3=s.rho_mol, Z=s.Z, Ares_J_mol=Ares,
            Hres_J_mol=Hres, Sres_J_mol_K=Srho,
            Sres_PT_J_mol_K=Spt, Gres_J_mol=Gres,
            rho_kg_m3=rhomass, lnphi=lnphi, converged=ok,
            message=ok ? "ok" : "property or pressure-closure failure")
end

function _failed_bubble(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN,n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

_sat_failure(message) = (P=NaN, rhoL=NaN, rhoV=NaN,
                         ok=false, message=message)

function _pure_trial(q, P, stationary)
    roots = _stable_roots(q, P, stationary)
    length(roots) >= 2 || return nothing
    L = _point(q, roots[end])
    V = _point(q, roots[1])
    # At equal pressure this equals ln(phi_L/phi_V), but this form
    # avoids subtracting logarithms of very small liquid Z values.
    dg = L.a+L.Z-V.a-V.Z+log(L.rho_number/V.rho_number)
    isfinite(dg) || return nothing
    return (P=P, dg=dg, L=L, V=V)
end

function _sat_result(d)
    ok = abs(d.dg) <= 2.0e-8 &&
         d.L.rho_mol > d.V.rho_mol*(1.0+1.0e-5)
    ok || return _sat_failure("pure coexistence residual or phase-separation failure")
    return (P=d.P, rhoL=d.L.rho_mol, rhoV=d.V.rho_mol,
            ok=true, message="ok")
end

function _pure_saturation(T, model)
    q = _prepare(T, [1.0], model)
    stationary = _stationary_points(q)
    length(stationary) >= 2 ||
        return _sat_failure("no distinct pure-fluid vapor-liquid branches")
    ps = [_point(q,e).P for e in stationary]
    positive = sort([p for p in ps if isfinite(p) && p > 0.0])
    isempty(positive) &&
        return _sat_failure("no positive-pressure pure-fluid coexistence interval")
    pmax = maximum(positive)
    targets = collect(exp.(range(log(pmax)-100.0,
                                log(pmax*(1.0-1.0e-9)); length=120)))
    bounds = vcat([0.0], unique(positive))
    fractions = (1.0e-8, 1.0e-5, 0.001, 0.01, 0.1, 0.25, 0.5,
                 0.75, 0.9, 0.99, 0.999, 0.99999, 1.0-1.0e-8)
    for j in 1:length(bounds)-1
        lo, hi = bounds[j], bounds[j+1]
        for f in fractions
            p = lo+f*(hi-lo)
            p > 0.0 && push!(targets, p)
        end
    end
    sort!(unique!(targets))
    previous = nothing
    for P in targets
        current = _pure_trial(q, P, stationary)
        if current === nothing
            previous = nothing
            continue
        end
        if current.dg == 0.0
            return _sat_result(current)
        end
        if previous !== nothing && signbit(previous.dg) != signbit(current.dg)
            lo = previous
            hi = current
            best = abs(lo.dg) < abs(hi.dg) ? lo : hi
            for iteration in 1:100
                pmid = exp((log(lo.P)+log(hi.P))/2.0)
                middle = _pure_trial(q, pmid, stationary)
                middle === nothing &&
                    return _sat_failure("lost the pure coexistence bracket")
                if abs(middle.dg) < abs(best.dg)
                    best = middle
                end
                if abs(middle.dg) < 1.0e-11
                    return _sat_result(middle)
                end
                if signbit(middle.dg) == signbit(lo.dg)
                    lo = middle
                else
                    hi = middle
                end
                if log(hi.P/lo.P) < 2.0e-12
                    break
                end
            end
            return _sat_result(best)
        end
        previous = current
    end
    return _sat_failure("no bracketed pure-fluid fugacity equality")
end

function _logweights(w)
    if w >= 0.0
        a = log1p(exp(-w))
        return (-a, -w-a)
    else
        a = log1p(exp(w))
        return (w-a, -a)
    end
end

function _logsumexp(a,b)
    c = max(a,b)
    return c+log(exp(a-c)+exp(b-c))
end

# Unknowns are log molecular densities and the logit of vapor composition.
# Chemical potentials permit negative intermediate pressures without log(Z).
function _bubble_function(T, x, model, qL, z)
    all(isfinite, z) || return nothing
    abs(z[1]) < 740.0 && abs(z[2]) < 740.0 && abs(z[3]) < 740.0 ||
        return nothing
    rhoL = exp(z[1])
    rhoV = exp(z[2])
    ly1, ly2 = _logweights(z[3])
    y = [exp(ly1), exp(ly2)]
    all(v -> v > 0.0, y) || return nothing
    qV = _prepare(T, y, model)
    etaL = rhoL*qL.B3
    etaV = rhoV*qV.B3
    0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX || return nothing
    # Packing fractions, not molecular densities, distinguish the branches:
    # large-chain liquid mixtures need not have larger molecular density.
    etaL > etaV*(1.0+1.0e-7) || return nothing
    L = _chemical(qL, model, rhoL)
    V = _chemical(qV, model, rhoV)
    _point_finite(L) && _point_finite(V) || return nothing
    all(isfinite, L.mu) && all(isfinite, V.mu) || return nothing
    scale = KB*T*1.0e30/qL.B3
    r = [
        (L.P-V.P)/scale,
        z[1]-z[2]+log(x[1])-ly1+L.mu[1]-V.mu[1],
        z[1]-z[2]+log(x[2])-ly2+L.mu[2]-V.mu[2]
    ]
    all(isfinite, r) || return nothing
    return (r=r, L=L, V=V, y=y)
end

function _bubble_local_accept(d)
    d === nothing && return false
    P = (d.L.P+d.V.P)/2.0
    return P > 0.0 && d.L.P > 0.0 && d.V.P > 0.0 &&
           d.L.slope > 0.0 && d.V.slope > 0.0 &&
           d.L.eta > d.V.eta*(1.0+1.0e-5) &&
           norm(d.r, Inf) < 2.0e-8 &&
           abs(d.L.P-d.V.P) <= max(1.0e-4,1.0e-8*P)
end

function _bubble_newton(fun, initial)
    z = copy(initial)
    data = fun(z)
    data === nothing && return nothing
    for iteration in 1:85
        _bubble_local_accept(data) && return data
        J = zeros(3,3)
        jacobian_ok = true
        for j in 1:3
            h = 2.0e-5*max(1.0,abs(z[j]))
            found = false
            for attempt in 1:6
                zp = copy(z)
                zm = copy(z)
                zp[j] += h
                zm[j] -= h
                fp = fun(zp)
                fm = fun(zm)
                if fp !== nothing && fm !== nothing
                    J[:,j] = (fp.r-fm.r)/(2.0*h)
                    found = true
                    break
                elseif fp !== nothing
                    J[:,j] = (fp.r-data.r)/h
                    found = true
                    break
                elseif fm !== nothing
                    J[:,j] = (data.r-fm.r)/h
                    found = true
                    break
                end
                h *= 0.2
            end
            if !found
                jacobian_ok = false
                break
            end
        end
        jacobian_ok && all(isfinite,J) || return nothing
        oldnorm = norm(data.r)
        updated = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 1.0)
            step = try
                if damping == 0.0
                    -(J \ data.r)
                else
                    -((transpose(J)*J+damping*I) \ (transpose(J)*data.r))
                end
            catch
                nothing
            end
            step === nothing && continue
            all(isfinite,step) || continue
            maximumstep = maximum(abs.(step))
            if maximumstep > 2.0
                step .*= 2.0/maximumstep
            end
            alpha = 1.0
            for search in 1:24
                trialz = z+alpha*step
                trial = fun(trialz)
                if trial !== nothing &&
                   (norm(trial.r) < oldnorm*(1.0-1.0e-4*alpha) ||
                    _bubble_local_accept(trial))
                    z = trialz
                    data = trial
                    updated = true
                    break
                end
                alpha *= 0.5
            end
            updated && break
        end
        updated || return nothing
    end
    return _bubble_local_accept(data) ? data : nothing
end

function _verify_bubble(T, x, model, qL, stationaryL, data)
    _bubble_local_accept(data) || return nothing
    P = (data.L.P+data.V.P)/2.0
    y = data.y/sum(data.y)
    qV = _prepare(T, y, model)
    lr = _stable_roots(qL, P, stationaryL)
    vr = _stable_roots(qV, P)
    isempty(lr) || isempty(vr) ? (return nothing) : nothing
    L = _chemical(qL, model, lr[end]/qL.B3)
    V = _chemical(qV, model, vr[1]/qV.B3)
    abs(log(L.rho_number/data.L.rho_number)) < 2.0e-5 || return nothing
    abs(log(V.rho_number/data.V.rho_number)) < 2.0e-5 || return nothing
    L.eta > V.eta*(1.0+1.0e-5) || return nothing
    eq = [log(x[i])+L.mu[i]-log(L.Z)-log(y[i])-V.mu[i]+log(V.Z)
          for i in 1:2]
    maximum(abs.(eq)) < 3.0e-7 || return nothing
    # Both phases must also be preferred to alternative homogeneous roots
    # at their respective compositions.
    glmin = minimum(_gred(_point(qL,e)) for e in lr)
    gvmin = minimum(_gred(_point(qV,e)) for e in vr)
    _gred(L) <= glmin+2.0e-7 || return nothing
    _gred(V) <= gvmin+2.0e-7 || return nothing
    return (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=L.rho_mol,
            rho_vapor_mol_m3=V.rho_mol, converged=true, message="ok")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary vapor-liquid bubble point. Exact pure endpoints
(and a one-component input) use pure-fluid saturation. Returns converged=false
when no verified, distinct coexistence solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    x = _composition(x_liquid, model.n)
    _masses(molar_mass_g_mol, model.n)
    active = findall(v -> v > 0.0, x)
    if length(active) == 1
        j = active[1]
        pure = _model([model.m[j]], [model.sigma[j]], [model.epsilon[j]],
                      zeros(1,1))
        sat = _pure_saturation(T, pure)
        if !sat.ok
            return _failed_bubble(model.n, sat.message)
        end
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true, message="ok")
    end

    qL = _prepare(T, x, model)
    stationaryL = _stationary_points(qL)
    scale = KB*T*1.0e30/qL.B3
    isfinite(scale) && scale > 0.0 ||
        return _failed_bubble(2,"nonfinite pressure scale")

    etas = [0.12, 0.20, 0.28, 0.36, 0.44, 0.52, 0.60]
    for fraction in (1.0e-7, 1.0e-5, 0.001, 0.02, 0.1, 0.4)
        roots = _stable_roots(qL, scale*fraction, stationaryL)
        !isempty(roots) && push!(etas, roots[end])
    end
    for e in stationaryL
        e+0.02 < ETA_MAX && push!(etas, e+0.02)
    end

    fun = z -> _bubble_function(T, x, model, qL, z)
    starts = Vector{Vector{Float64}}()
    wx = log(x[1])-log(x[2])
    for eta in _deduplicate(etas; tol=1.0e-5)
        point = _point(qL, eta)
        _point_finite(point) && point.slope > 0.0 || continue
        rhoL = eta/qL.B3
        L = _chemical(qL, model, rhoL)
        all(isfinite,L.mu) || continue
        l1 = log(rhoL)+log(x[1])+L.mu[1]
        l2 = log(rhoL)+log(x[2])+L.mu[2]
        ideal_logrho = _logsumexp(l1,l2)
        w = clamp(l1-l2,-700.0,700.0)
        for ww in (w, clamp(w-2.0,-700.0,700.0),
                   clamp(w+2.0,-700.0,700.0), clamp(wx,-700.0,700.0))
            ly1,ly2 = _logweights(ww)
            yy = [exp(ly1),exp(ly2)]
            qq = _prepare(T,yy,model)
            cap = log(0.60*eta/qq.B3)
            lv = min(ideal_logrho,cap)
            push!(starts,[log(rhoL),lv,ww])
        end
        for ratio in (0.005,0.05)
            ly1,ly2 = _logweights(w)
            qq = _prepare(T,[exp(ly1),exp(ly2)],model)
            lv = log(ratio*eta/qq.B3)
            push!(starts,[log(rhoL),lv,w])
        end
    end

    scored = Tuple{Float64,Vector{Float64}}[]
    for z in starts
        d = fun(z)
        d !== nothing && push!(scored,(norm(d.r),z))
    end
    sort!(scored; by=first)
    for item in scored
        candidate = _bubble_newton(fun,item[2])
        candidate === nothing && continue
        result = _verify_bubble(T,x,model,qL,stationaryL,candidate)
        result !== nothing && return result
    end
    return _failed_bubble(2,
        "no verified distinct vapor-liquid solution found by the bounded multistart solver")
end

end