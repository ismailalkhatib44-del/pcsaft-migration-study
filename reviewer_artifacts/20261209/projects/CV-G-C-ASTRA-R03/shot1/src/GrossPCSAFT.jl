module GrossPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-10)

# Gross's supplied full-precision constants. Rows correspond to powers 0:6.
const AP = [
     0.91056314451539  -0.30840169182720  -0.09061483509767
     0.63612814494991   0.18605311591713   0.45278428063920
     2.68613478913903  -2.50300472586548   0.59627007280101
   -26.5473624914884   21.4197936296668   -1.72418291311787
    97.7592087835073  -65.2558853303492   -4.13021125311661
  -159.591540865600    83.3186804808856   13.7766318697211
    91.2977740839123  -33.7469229297323   -8.67284703679646
]

const BP = [
    0.72409469413165        -0.57554980753450        0.09768831158356
    (1.11913959304690*2)    (0.34975477607218*2)    (-0.12787874908050*2)
    (-1.33419498282114*3)   (1.29752244631769*3)    (-3.05195205099107*3)
    (-5.25089420371162*4)   (-4.30386791194303*4)   (5.16051899359931*4)
    (5.37112827253230*5)    (38.5344528930499*5)    (-7.76088601041257*5)
    (34.4252230677698*6)    (-26.9710769414608*6)   (15.6044623461691*6)
    (-50.8003365888685*7)   (-23.6010990650801*7)   (-4.23812936930675*7)
]

# A scalar second-order forward derivative. dd stores the actual second
# derivative, not a Taylor coefficient. No finite differences enter the EOS,
# fugacity coefficients, or caloric properties.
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

Base.:*(a::D2, b::D2) =
    D2(a.v*b.v, a.d*b.v+a.v*b.d,
       a.dd*b.v+2.0*a.d*b.d+a.v*b.dd)
Base.:*(a::D2, b::Real) = D2(a.v*b, a.d*b, a.dd*b)
Base.:*(a::Real, b::D2) = b*a

function Base.inv(a::D2)
    iv = inv(a.v)
    return D2(iv, -a.d*iv^2, 2.0*a.d^2*iv^3-a.dd*iv^2)
end
Base.:/(a::D2, b::D2) = a*inv(b)
Base.:/(a::D2, b::Real) = a*inv(b)
Base.:/(a::Real, b::D2) = a*inv(b)

function Base.:^(a::D2, n::Integer)
    n == 0 && return one(D2)
    n == 1 && return a
    return D2(a.v^n, n*a.v^(n-1)*a.d,
              n*(n-1)*a.v^(n-2)*a.d^2+n*a.v^(n-1)*a.dd)
end

function Base.exp(a::D2)
    e = exp(a.v)
    return D2(e, e*a.d, e*(a.dd+a.d^2))
end

function Base.log(a::D2)
    return D2(log(a.v), a.d/a.v, a.dd/a.v-(a.d/a.v)^2)
end

function Base.log1p(a::D2)
    u = 1.0+a.v
    return D2(log1p(a.v), a.d/u, a.dd/u-(a.d/u)^2)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$label must be finite"))
    return w
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    w = Float64(v)
    isfinite(w) && w > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return w
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(xx) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component vectors must have identical lengths"))
    all(>(0.0), mm) || throw(ArgumentError("m must be positive"))
    all(>(0.0), ss) || throw(ArgumentError("sigma_A must be positive"))
    all(>(0.0), ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(>=(0.0), xx) || throw(ArgumentError("mole fractions cannot be negative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx-1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    xx ./= sx

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be n by n"))
    all(z -> z isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i,i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i,i] = 0.0
        for j in 1:i-1
            abs(kk[i,j]-kk[j,i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5*(kk[i,j]+kk[j,i])
            kk[i,j] = v
            kk[j,i] = v
        end
    end
    return xx, Model(mm, ss, ee, kk)
end

function _masses(mass, n)
    mw = _vector(mass, "molar_mass_g_mol")
    length(mw) == n || throw(ArgumentError("molar mass vector has wrong length"))
    all(>(0.0), mw) || throw(ArgumentError("molar masses must be positive"))
    return mw
end

# Preparation also accepts D2 temperature or unconstrained D2 mole fractions.
# Such internal derivative coordinates must not be normalized.
function _prepare(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i]*(1.0-0.12*exp(-3.0*model.epsilon[i]/T))
         for i in 1:n]
    seed = zero(T+x[1])
    mbar = seed
    c1 = seed
    c2 = seed
    c3 = seed
    for i in 1:n
        w = x[i]*model.m[i]
        mbar += w
        c1 += w*d[i]
        c2 += w*d[i]^2
        c3 += w*d[i]^3
    end
    c0 = (pi/6.0)*mbar
    c1 *= pi/6.0
    c2 *= pi/6.0
    c3 *= pi/6.0

    f1 = (mbar-1.0)/mbar
    f2 = f1*(mbar-2.0)/mbar
    aa = [AP[k,1]+f1*AP[k,2]+f2*AP[k,3] for k in 1:7]
    bb = [BP[k,1]+f1*BP[k,2]+f2*BP[k,3] for k in 1:7]

    order1 = seed
    order2 = seed
    for i in 1:n, j in 1:n
        sigmaij = 0.5*(model.sigma[i]+model.sigma[j])
        eij = sqrt(model.epsilon[i])*sqrt(model.epsilon[j])*
              (1.0-model.kij[i,j])/T
        w = x[i]*x[j]*model.m[i]*model.m[j]*sigmaij^3
        order1 += w*eij
        order2 += w*eij^2
    end
    return (T=T, x=x, m=model.m, d=d, mbar=mbar,
            c0=c0, c1=c1, c2=c2, c3=c3,
            aa=aa, bb=bb, order1=order1, order2=order2,
            scale=R*T/(NUMBER_DENSITY_FACTOR*c3))
end

function _poly(c, eta)
    v = c[7]
    for k in 6:-1:1
        v = v*eta+c[k]
    end
    return v
end

# Reduced residual Helmholtz energy, Ares/(nRT).
# Moment ratios remove divisions by density and retain the exact zero-density
# limit. log1p avoids loss of accuracy in the dilute limit.
function _a_eta(p, eta)
    u = 1.0-eta
    z2 = eta*p.c2/p.c3
    q1 = 3.0*p.c1*p.c2/(p.c0*p.c3)
    q2 = p.c2^3/(p.c0*p.c3^2)
    ahs = q1*eta/u + q2*eta/u^2 + (q2-1.0)*log1p(-eta)
    ahc = p.mbar*ahs
    for i in eachindex(p.x)
        gminus1 = eta/u + 1.5*p.d[i]*z2/u^2 +
                  0.5*p.d[i]^2*z2^2/u^3
        ahc -= p.x[i]*(p.m[i]-1.0)*log1p(gminus1)
    end

    # Corrected A.11: the entire expression is inverted.
    c1 = inv(1.0+p.mbar*(8.0*eta-2.0*eta^2)/u^4 +
             (1.0-p.mbar)*(20.0*eta-27.0*eta^2+
                           12.0*eta^3-2.0*eta^4)/(u*(2.0-eta))^2)
    number_density = eta/p.c3
    adisp = -2.0*pi*number_density*_poly(p.aa, eta)*p.order1 -
             pi*number_density*p.mbar*c1*_poly(p.bb, eta)*p.order2
    return ahc+adisp
end

_a(p, number_density) = _a_eta(p, number_density*p.c3)

function _eos_eta(p, eta::Float64)
    a = _a_eta(p, D2(eta, 1.0, 0.0))
    z = 1.0+eta*a.d
    slope = 1.0+2.0*eta*a.d+eta^2*a.dd
    return (P=p.scale*eta*z, Z=z, a=a.v,
            dp=p.scale*slope, slope=slope)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous EOS at specified molar density. Zero density returns
the exact ideal-gas limit. A finite negative calculated pressure is allowed
for a specified-density metastable/unstable state. `mechanically_stable`
separately reports the sign of dP/drho.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    xx, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    p = _prepare(T, xx, model)
    eta = rho*NUMBER_DENSITY_FACTOR*p.c3
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below closest packing"))
    e = _eos_eta(p, eta)
    ares = R*T*e.a
    good = all(isfinite, (e.P, e.Z, ares, e.dp))
    return (P_Pa=e.P, Z=e.Z, Ares_J_mol=ares, converged=good,
            eta=eta, dP_drho=e.dp*NUMBER_DENSITY_FACTOR*p.c3,
            mechanically_stable=e.slope > 0.0)
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0)-1.0)/2.0
    a = hi-ratio*(hi-lo)
    b = lo+ratio*(hi-lo)
    fa = f(a)
    fb = f(b)
    for _ in 1:55
        if fa <= fb
            hi = b
            b = a
            fb = fa
            a = hi-ratio*(hi-lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo+ratio*(hi-lo)
            fb = f(b)
        end
    end
    return fa <= fb ? a : b
end

function _slope_root(p, lo, hi)
    flo = _eos_eta(p, lo).slope
    for _ in 1:80
        mid = 0.5*(lo+hi)
        fm = _eos_eta(p, mid).slope
        if fm == 0.0 || hi-lo <= 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return 0.5*(lo+hi)
end

# Split each isotherm at its stationary pressures. A combination of a
# logarithmic grid, a linear grid, and refinement of missed shallow extrema
# helps retain narrow vapor/liquid loops near criticality.
function _curve(T, x, model)
    p = _prepare(T, x, model)
    grid = vcat([0.0],
                exp.(range(log(1.0e-14), log(0.02), length=90)),
                collect(range(0.001, ETA_LIMIT, length=640)))
    sort!(grid)
    unique!(grid)
    slopes = [_eos_eta(p, q).slope for q in grid]
    all(isfinite, slopes) ||
        throw(ErrorException("nonfinite EOS while constructing an isotherm"))

    extra = Float64[]
    for j in 2:length(grid)-1
        a, b, c = slopes[j-1], slopes[j], slopes[j+1]
        if b > 0.0 && b < a && b < c
            q = _golden_minimum(t -> _eos_eta(p, t).slope,
                                grid[j-1], grid[j+1])
            push!(extra, q)
        elseif b < 0.0 && b > a && b > c
            q = _golden_minimum(t -> -_eos_eta(p, t).slope,
                                grid[j-1], grid[j+1])
            push!(extra, q)
        end
    end
    if !isempty(extra)
        append!(grid, extra)
        sort!(grid)
        unique!(grid)
        slopes = [_eos_eta(p, q).slope for q in grid]
    end

    turns = Float64[]
    for j in 1:length(grid)-1
        if slopes[j] == 0.0
            push!(turns, grid[j])
        elseif signbit(slopes[j]) != signbit(slopes[j+1])
            push!(turns, _slope_root(p, grid[j], grid[j+1]))
        end
    end
    sort!(turns)
    clean = Float64[]
    for q in turns
        if q > 0.0 && q < ETA_LIMIT &&
           (isempty(clean) || q-clean[end] > 5.0e-12)
            push!(clean, q)
        end
    end
    return (T=T, x=x, model=model, p=p, turns=clean)
end

function _root_interval(p, P, lo, hi)
    flo = _eos_eta(p, lo).P-P
    fhi = _eos_eta(p, hi).P-P
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) == signbit(fhi) && return nothing

    ideal_eta = P/p.scale
    eta = lo < ideal_eta < hi ? ideal_eta : 0.5*(lo+hi)
    tolerance = max(1.0e-10, 5.0e-12*P)
    for _ in 1:110
        e = _eos_eta(p, eta)
        f = e.P-P
        abs(f) <= tolerance && return eta

        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
            fhi = f
        end
        trial = eta-f/e.dp
        if !isfinite(trial) || !(lo < trial < hi)
            trial = 0.5*(lo+hi)
        end
        if trial == eta || trial == lo || trial == hi
            break
        end
        eta = trial
    end
    candidates = (lo, eta, hi)
    errors = [abs(_eos_eta(p, q).P-P) for q in candidates]
    k = argmin(errors)
    return errors[k] <= 1.0e-8*max(P, 1.0) ? candidates[k] : nothing
end

function _density_roots(curve, P)
    bounds = vcat([0.0], curve.turns, [ETA_LIMIT])
    roots = Float64[]
    for j in 1:length(bounds)-1
        q = _root_interval(curve.p, P, bounds[j], bounds[j+1])
        q === nothing && continue
        q > 0.0 || continue
        e = _eos_eta(curve.p, q)
        isfinite(e.Z) && e.Z > 0.0 && e.slope > 0.0 || continue
        if isempty(roots) ||
           abs(q-roots[end]) > 1.0e-9*max(q, 1.0e-9)
            push!(roots, q)
        end
    end
    return roots
end

_g(e) = e.a+(e.Z-1.0)-log(e.Z)

# A.33, differentiating each mole fraction independently at fixed number
# density. In particular, differentiating the explicit x_i in the chain
# term retains the term omitted from the printed A.35.
function _chemical(p, eta, model)
    e = _eos_eta(p, eta)
    n = length(p.x)
    if n == 1
        mu = [e.a+e.Z-1.0]
    else
        nr = eta/p.c3
        ax = Vector{Float64}(undef, n)
        for i in 1:n
            xd = [D2(p.x[j], j == i ? 1.0 : 0.0, 0.0) for j in 1:n]
            ax[i] = _a(_prepare(p.T, xd, model), nr).d
        end
        weighted = sum(p.x .* ax)
        mu = [e.a+(e.Z-1.0)+ax[i]-weighted for i in 1:n]
    end
    return (P=e.P, Z=e.Z, a=e.a, dp=e.dp, slope=e.slope, mu=mu)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `vapor` selects the lowest mechanically stable
density root, `liquid` the highest, and `stable` the root with minimum
homogeneous molar Gibbs energy. Ares and Sres_J_mol_K use an ideal gas at
the same T and density, matching the supplied public entropy convention.
Hres, Gres, and the additional Sres_TP_J_mol_K use the same T and P.
The two entropy departures satisfy Sres_TP = Sres + R*log(Z), per A.47.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    curve = _curve(T, xx, model)
    roots = _density_roots(curve, P)
    isempty(roots) && return _failed_state(length(xx),
        "No mechanically stable density root found below closest packing")
    k = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        argmin([_g(_eos_eta(curve.p, q)) for q in roots])
    end
    eta = roots[k]
    p = curve.p
    e = _chemical(p, eta, model)
    nr = eta/p.c3
    rho = nr/NUMBER_DENSITY_FACTOR

    # Temperature derivative at fixed molecular number density, not eta.
    aT = _a(_prepare(D2(T, 1.0, 0.0), xx, model), nr).d
    logz = log(e.Z)
    ares = R*T*e.a
    hres = R*T*(-T*aT+e.Z-1.0)
    # A.47 distinguishes equal-density and equal-pressure ideal references.
    # The required public entropy output uses the equal-density reference.
    sres = R*(-T*aT-e.a)
    sres_tp = sres+R*logz
    gres = R*T*(e.a+e.Z-1.0-logz)
    lnphi = e.mu .- logz
    good = all(isfinite, (rho, e.Z, ares, hres, sres, sres_tp, gres)) &&
           all(isfinite, lnphi) &&
           abs(e.P-P) <= 1.0e-8*max(P, 1.0)
    return (rho_mol_m3=rho, rho_kg_m3=rho*sum(xx .* mass)/1000.0,
            Z=e.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_TP_J_mol_K=sres_tp,
            Gres_J_mol=gres, lnphi=lnphi,
            converged=good, P_Pa=e.P, eta=eta,
            dP_drho=e.dp*NUMBER_DENSITY_FACTOR*p.c3,
            root_count=length(roots), phase=ph,
            message=good ? "converged" : "property or pressure check failed")
end

function _sat_at(curve, logP)
    P = exp(logP)
    roots = _density_roots(curve, P)
    length(roots) >= 2 || return nothing
    ev = _eos_eta(curve.p, roots[1])
    el = _eos_eta(curve.p, roots[end])
    ev.Z > 0.0 && el.Z > 0.0 || return nothing
    f = _g(el)-_g(ev)
    isfinite(f) || return nothing
    return (f=f, P=P, eta_liquid=roots[end], eta_vapor=roots[1])
end

# Pure-fluid saturation uses equal fugacities between distinct density roots.
function _saturation(T, model)
    curve = _curve(T, [1.0], model)
    length(curve.turns) >= 2 || return nothing
    pressures = [_eos_eta(curve.p, q).P for q in curve.turns]
    pmax = maximum(pressures)
    pmin = minimum(pressures)
    pmax > 0.0 || return nothing
    lower = max(pmax*1.0e-18, pmin > 0.0 ? pmin*(1.0+1.0e-9) : 0.0)
    upper = pmax*(1.0-1.0e-9)
    0.0 < lower < upper || return nothing

    lo = log(lower)
    hi = log(upper)
    left = _sat_at(curve, lo)
    right = _sat_at(curve, hi)
    bracketed = left !== nothing && right !== nothing &&
                signbit(left.f) != signbit(right.f)
    if !bracketed
        previous = nothing
        previous_q = NaN
        for q in range(lo, hi, length=100)
            current = _sat_at(curve, q)
            current === nothing && continue
            if previous !== nothing &&
               signbit(previous.f) != signbit(current.f)
                lo = previous_q
                hi = q
                left = previous
                right = current
                bracketed = true
                break
            end
            previous = current
            previous_q = q
        end
    end
    bracketed || return nothing

    answer = nothing
    for _ in 1:90
        mid = 0.5*(lo+hi)
        current = _sat_at(curve, mid)
        current === nothing && return nothing
        answer = current
        if abs(current.f) <= 2.0e-10 || hi-lo <= 2.0e-11
            break
        end
        if signbit(current.f) == signbit(left.f)
            lo = mid
            left = current
        else
            hi = mid
            right = current
        end
    end
    answer === nothing && return nothing
    abs(answer.f) < 2.0e-7 || return nothing
    answer.eta_liquid > answer.eta_vapor*(1.0+1.0e-6) || return nothing
    return (P=answer.P, curve=curve,
            eta_liquid=answer.eta_liquid, eta_vapor=answer.eta_vapor)
end

_pure_model(model, i) =
    Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1,1))

# Initial guesses only. Above a pure component's critical temperature,
# extrapolate two EOS saturation pressures in inverse temperature.
# The final bubble solution always satisfies the full mixture EOS.
function _volatility_guess(T, model)
    s = _saturation(T, model)
    s !== nothing && return s.P
    t = T
    for _ in 1:12
        t *= 0.8
        s1 = _saturation(t, model)
        s1 === nothing && continue
        s2 = _saturation(0.9*t, model)
        if s2 !== nothing
            slope = (log(s1.P)-log(s2.P))/(1.0/t-1.0/(0.9*t))
            value = log(s1.P)+slope*(1.0/T-1.0/t)
            return exp(clamp(value, log(1.0e-8), log(1.0e12)))
        end
        return s1.P
    end
    p = _prepare(T, [1.0], model)
    value = log(p.scale)+4.0-3.0*model.m[1]*model.epsilon[1]/T
    return exp(clamp(value, log(1.0e-8), log(1.0e12)))
end

# Both components remain positive even if one rounds to 1 in Float64.
function _binary_fraction(q)
    if q >= 0.0
        t = exp(-q)
        return [1.0/(1.0+t), t/(1.0+t)]
    else
        t = exp(q)
        return [t/(1.0+t), 1.0/(1.0+t)]
    end
end

function _bubble_residual(q, curveL, model)
    all(isfinite, q) || return nothing
    -100.0 < q[1] < log(ETA_LIMIT) || return nothing
    -100.0 < q[2] < log(ETA_LIMIT) || return nothing
    abs(q[3]) < 500.0 || return nothing

    etaL = exp(q[1])
    etaV = exp(q[2])
    y = _binary_fraction(q[3])
    pL = curveL.p
    pV = _prepare(curveL.T, y, model)
    nrL = etaL/pL.c3
    nrV = etaV/pV.c3
    nrL > nrV*(1.0+1.0e-7) || return nothing

    el = _chemical(pL, etaL, model)
    ev = _chemical(pV, etaV, model)
    ratio = nrL/nrV
    sq = sqrt(ratio)
    logr = log(ratio)
    x = curveL.x

    # Equality of pressure and chemical potentials. Chemical potentials
    # remain defined during iterations that cross negative-pressure regions.
    residual = [
        sq*el.Z-ev.Z/sq,
        logr+log(x[1])-log(y[1])+el.mu[1]-ev.mu[1],
        logr+log(x[2])-log(y[2])+el.mu[2]-ev.mu[2]
    ]
    all(isfinite, residual) || return nothing
    return (r=residual, y=y, etaL=etaL, etaV=etaV,
            nrL=nrL, nrV=nrV, el=el, ev=ev, pV=pV)
end

function _bubble_converged(b)
    b.el.P > 0.0 && b.ev.P > 0.0 || return false
    b.el.slope > 0.0 && b.ev.slope > 0.0 || return false
    relative_pressure = abs(b.el.P-b.ev.P)/max(b.el.P, b.ev.P)
    return relative_pressure <= 2.0e-8 &&
           max(abs(b.r[2]), abs(b.r[3])) <= 2.0e-9
end

# Finite differences are used only for the nonlinear equilibrium solver's
# Jacobian. Each residual contains analytically differentiated EOS values.
function _newton_bubble(q0, curveL, model)
    q = copy(q0)
    for iteration in 1:85
        b = _bubble_residual(q, curveL, model)
        b === nothing && return nothing
        _bubble_converged(b) && return (b=b, iterations=iteration)
        jac = Matrix{Float64}(undef, 3, 3)
        step = 2.0e-5
        for j in 1:3
            qp = copy(q)
            qm = copy(q)
            qp[j] += step
            qm[j] -= step
            bp = _bubble_residual(qp, curveL, model)
            bm = _bubble_residual(qm, curveL, model)
            if bp !== nothing && bm !== nothing
                jac[:,j] = (bp.r-bm.r)/(2.0*step)
            elseif bp !== nothing
                jac[:,j] = (bp.r-b.r)/step
            elseif bm !== nothing
                jac[:,j] = (b.r-bm.r)/step
            else
                return nothing
            end
        end
        delta = try
            -(jac \ b.r)
        catch err
            err isa InterruptException && rethrow()
            return nothing
        end
        all(isfinite, delta) || return nothing
        largest = maximum(abs, delta)
        largest > 0.0 || return nothing
        alpha = min(1.0, 2.0/largest)
        old_merit = sum(abs2, b.r)
        accepted = false
        for _ in 1:26
            trialq = q+alpha*delta
            trial = _bubble_residual(trialq, curveL, model)
            if trial !== nothing &&
               sum(abs2, trial.r) < old_merit*(1.0-1.0e-4*alpha)
                q = trialq
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Re-solve both densities at the final common pressure and confirm that the
# solution uses the outer liquid/vapor roots rather than an internal loop.
function _finish_bubble(candidate, curveL, model)
    b = candidate.b
    P = 0.5*(b.el.P+b.ev.P)
    curveV = _curve(curveL.T, b.y, model)
    rootsL = _density_roots(curveL, P)
    rootsV = _density_roots(curveV, P)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    etaL = rootsL[end]
    etaV = rootsV[1]
    abs(etaL/b.etaL-1.0) <= 2.0e-5 || return nothing
    abs(etaV/b.etaV-1.0) <= 2.0e-5 || return nothing

    el = _chemical(curveL.p, etaL, model)
    ev = _chemical(curveV.p, etaV, model)
    rhoL = etaL/(curveL.p.c3*NUMBER_DENSITY_FACTOR)
    rhoV = etaV/(curveV.p.c3*NUMBER_DENSITY_FACTOR)
    rhoL > rhoV*(1.0+1.0e-6) || return nothing
    phiL = el.mu .- log(el.Z)
    phiV = ev.mu .- log(ev.Z)
    residual = log.(curveL.x) .+ phiL .- log.(b.y) .- phiV
    maximum(abs, residual) <= 2.0e-7 || return nothing
    return (P_Pa=P, y_vapor=copy(b.y),
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
            converged=true, lnphi_liquid=phiL, lnphi_vapor=phiV,
            fugacity_log_residual=maximum(abs, residual),
            iterations=candidate.iterations, message="converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary vapor-liquid bubble point using distinct,
mechanically stable liquid and vapor roots. Pure-fluid and zero-fraction
endpoints are also supported. Failure returns `converged=false`, NaN
properties, and a diagnostic message. No compound-name database is used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, model = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    n = length(x)
    present = findall(>(0.0), x)

    if length(present) == 1
        i = present[1]
        sat = _saturation(T, _pure_model(model, i))
        sat === nothing && return _failed_bubble(n,
            "No distinct pure-fluid saturation roots found at this temperature")
        y = zeros(n)
        y[i] = 1.0
        scale = sat.curve.p.c3*NUMBER_DENSITY_FACTOR
        return (P_Pa=sat.P, y_vapor=y,
                rho_liquid_mol_m3=sat.eta_liquid/scale,
                rho_vapor_mol_m3=sat.eta_vapor/scale,
                converged=true, message="pure-fluid saturation")
    end

    curveL = _curve(T, x, model)
    volatility = [_volatility_guess(T, _pure_model(model, i)) for i in 1:2]
    weights = x .* volatility
    P0 = sum(weights)
    y0 = weights/P0
    guesses = [y0, [0.99,0.01], [0.9,0.1], [0.5,0.5],
               [0.1,0.9], [0.01,0.99],
               [1.0-1.0e-6,1.0e-6], [1.0e-6,1.0-1.0e-6]]
    factors = (1.0, 0.5, 0.2, 2.0, 0.05, 5.0, 0.01)
    for y in guesses
        curveV = _curve(T, y, model)
        for factor in factors
            P = P0*factor
            rootsL = _density_roots(curveL, P)
            rootsV = _density_roots(curveV, P)
            isempty(rootsL) && continue
            isempty(rootsV) && continue
            etaL = rootsL[end]
            etaV = rootsV[1]
            nrL = etaL/curveL.p.c3
            nrV = etaV/curveV.p.c3
            nrL > nrV*(1.0+1.0e-5) || continue
            q = [log(etaL), log(etaV), log(y[1])-log(y[2])]
            candidate = _newton_bubble(q, curveL, model)
            candidate === nothing && continue
            result = _finish_bubble(candidate, curveL, model)
            result !== nothing && return result
        end
    end
    return _failed_bubble(n,
        "No distinct vapor-liquid bubble point converged from the EOS-based starts")
end

end