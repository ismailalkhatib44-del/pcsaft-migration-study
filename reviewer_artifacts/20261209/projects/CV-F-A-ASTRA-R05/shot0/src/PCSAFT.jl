module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = 0.74048

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
            -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
            21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
            -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
            -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
            -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
            20.642075974, -38.804430052, 93.626774077, -29.666905585)

# A scalar forward jet carrying the value and the first two derivatives.
# Derivatives are actual derivatives, not Taylor coefficients.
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

function Base.inv(a::Jet)
    iv = inv(a.v)
    Jet(iv, -a.d*iv^2, 2*a.d^2*iv^3-a.dd*iv^2)
end

Base.:/(a::Jet, b::Jet) = a*inv(b)
Base.:/(a::Jet, b::Real) = a*inv(b)
Base.:/(a::Real, b::Jet) = a*inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0, 0.0, 0.0)
    n < 0 && return inv(a^(-n))
    result = Jet(1.0, 0.0, 0.0)
    base = a
    power = n
    while power > 0
        if isodd(power)
            result = result*base
        end
        power = power >> 1
        if power > 0
            base = base*base
        end
    end
    result
end

function Base.exp(a::Jet)
    ev = exp(a.v)
    Jet(ev, ev*a.d, ev*(a.dd+a.d^2))
end

Base.log(a::Jet) =
    Jet(log(a.v), a.d/a.v, a.dd/a.v-(a.d/a.v)^2)

Base.log1p(a::Jet) =
    Jet(log1p(a.v), a.d/(1+a.v),
        a.dd/(1+a.v)-(a.d/(1+a.v))^2)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    f = Float64(v)
    isfinite(f) && f > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    f
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64[t for t in v]
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    result
end

function _inputs(x, m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    xx = _vector(x, "x")
    length(ss) == n && length(ee) == n && length(xx) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(>(0), mm) && all(>(0), ss) && all(>(0), ee) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be positive"))
    all(>=(0), xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0 && abs(sx-1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i,i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i,i] = 0.0
        for j in 1:i-1
            abs(kk[i,j]-kk[j,i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            pair = (kk[i,j]+kk[j,i])/2
            kk[i,j] = pair
            kk[j,i] = pair
        end
    end
    xx, Parameters(mm, ss, ee, kk)
end

function _masses(mw, n)
    result = _vector(mw, "molar_mass_g_mol")
    length(result) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(>(0), result) ||
        throw(ArgumentError("molar masses must be positive"))
    result
end

# Preparation accepts either ordinary scalars or directional jets.
# In composition differentiation x is deliberately not renormalized.
function _prepare(T, x, p::Parameters)
    n = length(p.m)
    d = [p.sigma[i]*(1-0.12*exp(-3*p.epsilon[i]/T)) for i in 1:n]
    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        w = x[i]*p.m[i]
        q0 = q0+w
        q1 = q1+w*d[i]
        q2 = q2+w*d[i]^2
        q3 = q3+w*d[i]^3
    end
    mb = q0
    f1 = (mb-1)/mb
    f2 = f1*(mb-2)/mb
    ac = [A0[j]+f1*A1[j]+f2*A2[j] for j in 1:7]
    bc = [B0[j]+f1*B1[j]+f2*B2[j] for j in 1:7]
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sij = (p.sigma[i]+p.sigma[j])/2
        eij = sqrt(p.epsilon[i])*sqrt(p.epsilon[j])*(1-p.kij[i,j])/T
        w = x[i]*x[j]*p.m[i]*p.m[j]*sij^3
        s1 = s1+w*eij
        s2 = s2+w*eij^2
    end
    weights = [x[i]*(p.m[i]-1) for i in 1:n]
    (d=d, q0=q0, q1=q1, q2=q2, q3=q3, mb=mb,
     ac=ac, bc=bc, s1=s1, s2=s2, weights=weights)
end

_eta_per_rho(k) = (pi/6)*NUMBER_DENSITY_FACTOR*k.q3

# Dimensionless residual Helmholtz energy Ares/(n R T).
# The hard-sphere expression is algebraically A.6 with density factors
# cancelled, so it remains regular at zero density.
function _helmholtz_eta(eta, k)
    u = 1-eta
    zeta2 = eta*k.q2/k.q3
    ratio1 = k.q1*k.q2/(k.q0*k.q3)
    ratio2 = k.q2^3/(k.q0*k.q3^2)
    ahs = 3*ratio1*eta/u + ratio2*eta/u^2 +
          (ratio2-1)*log1p(-eta)
    ahc = k.mb*ahs
    for i in eachindex(k.d)
        di = k.d[i]
        gm1 = eta/u + 1.5*di*zeta2/u^2 +
              0.5*di^2*zeta2^2/u^3
        ahc = ahc-k.weights[i]*log1p(gm1)
    end
    integral1 = 0.0
    integral2 = 0.0
    for j in 7:-1:1
        integral1 = k.ac[j]+eta*integral1
        integral2 = k.bc[j]+eta*integral2
    end
    c1 = inv(1+k.mb*(8*eta-2*eta^2)/u^4 +
             (1-k.mb)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/
             (u*(2-eta))^2)
    number_density = 6*eta/(pi*k.q3)
    adisp = -2*pi*number_density*integral1*k.s1 -
            pi*number_density*k.mb*c1*integral2*k.s2
    ahc+adisp
end

_helmholtz(rho, k) = _helmholtz_eta(rho*_eta_per_rho(k), k)

function _at_eta(k, T, eta)
    aj = _helmholtz_eta(Jet(eta, 1.0, 0.0), k)
    Z = 1+eta*aj.d
    rho = eta/_eta_per_rho(k)
    slope = 1+2*eta*aj.d+eta^2*aj.dd
    (a=aj.v, Z=Z, rho=rho, P=rho*R*T*Z, slope=slope)
end

# Residual chemical potentials, including the derivative of the explicit
# x_i (m_i-1) factor in the chain contribution.
function _phase_data(T, eta, x, p, k)
    st = _at_eta(k, T, eta)
    ax = zeros(length(x))
    for j in eachindex(x)
        xj = [Jet(x[i], i == j ? 1.0 : 0.0, 0.0)
              for i in eachindex(x)]
        ax[j] = _helmholtz(st.rho, _prepare(T, xj, p)).d
    end
    correction = sum(x .* ax)
    mu = [st.a+st.Z-1+ax[i]-correction for i in eachindex(x)]
    (a=st.a, Z=st.Z, rho=st.rho, P=st.P, slope=st.slope, mu=mu)
end

const ETA_GRID = sort!(unique!(vcat(
    [0.0],
    exp.(range(log(1e-14), log(0.02); length=140)),
    collect(range(0.02, ETA_MAX; length=720))
)))

_opposite(a, b) = signbit(a) != signbit(b)

function _bisect(f, lower, upper)
    fl = f(lower)
    fu = f(upper)
    fl == 0 && return lower
    fu == 0 && return upper
    isfinite(fl) && isfinite(fu) && _opposite(fl, fu) ||
        throw(ArgumentError("root is not finitely bracketed"))
    best = abs(fl) < abs(fu) ? lower : upper
    bestf = min(abs(fl), abs(fu))
    for iteration in 1:110
        mid = lower+(upper-lower)/2
        (mid == lower || mid == upper) && break
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root residual"))
        if abs(fm) < bestf
            best, bestf = mid, abs(fm)
        end
        fm == 0 && return mid
        if _opposite(fl, fm)
            upper, fu = mid, fm
        else
            lower, fl = mid, fm
        end
    end
    best
end

# Locate spinodals first, then solve on every increasing pressure interval.
# This avoids selecting the mechanically unstable middle root.
function _stable_roots(k, T, P)
    cuts = Float64[0.0]
    previous_eta = ETA_GRID[1]
    previous_slope = _at_eta(k, T, previous_eta).slope
    for eta in ETA_GRID[2:end]
        current_slope = _at_eta(k, T, eta).slope
        if isfinite(previous_slope) && isfinite(current_slope)
            if current_slope == 0
                push!(cuts, eta)
            elseif previous_slope != 0 &&
                   _opposite(previous_slope, current_slope)
                spin = _bisect(t -> _at_eta(k, T, t).slope,
                               previous_eta, eta)
                push!(cuts, spin)
            end
        end
        previous_eta, previous_slope = eta, current_slope
    end
    push!(cuts, ETA_MAX)
    sort!(unique!(cuts))
    roots = Float64[]
    for i in 1:length(cuts)-1
        lo, hi = cuts[i], cuts[i+1]
        _at_eta(k, T, (lo+hi)/2).slope > 0 || continue
        pl = _at_eta(k, T, lo).P
        ph = _at_eta(k, T, hi).P
        isfinite(pl) && isfinite(ph) || continue
        pl <= P <= ph || continue
        root = if pl == P
            lo
        elseif ph == P
            hi
        else
            _bisect(t -> _at_eta(k, T, t).P-P, lo, hi)
        end
        st = _at_eta(k, T, root)
        if root > 0 && st.Z > 0 && st.slope > 0 &&
           abs(st.P-P) <= max(1e-6, 1e-8*P)
            if isempty(roots) || abs(root-roots[end]) > 1e-10
                push!(roots, root)
            end
        end
    end
    roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Fixed-density PC-SAFT. Density is in mol/m3. Zero density is accepted
and returns the ideal-gas limit. Packing fractions above 0.74048 are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    k = _prepare(T, xx, p)
    eta = rho*_eta_per_rho(k)
    0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside [0, 0.74048]"))
    st = _at_eta(k, T, eta)
    ok = all(isfinite, (st.P, st.Z, st.a))
    (P_Pa=st.P, Z=st.Z, Ares_J_mol=R*T*st.a,
     converged=ok, packing_fraction=eta,
     mechanically_stable=st.slope > 0,
     dP_drho=R*T*st.slope)
end

function _state_failure(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
     lnphi=fill(NaN, n), phi=fill(NaN, n),
     converged=false, message=message)
end

"""
    evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Select a mechanically stable density root. "vapor" selects the lowest,
"liquid" the highest, and "stable" the lowest molar Gibbs energy among roots.

Sres_J_mol_K is the residual entropy at the same T and density as the
ideal-gas reference, matching the supplied numerical reference table.
Sres_TP_J_mol_K additionally gives the same-T-and-P residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    k = _prepare(T, xx, p)
    roots = _stable_roots(k, T, P)
    isempty(roots) &&
        return _state_failure(length(xx), "No stable density root was resolved")
    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        gibbs = [begin
            s = _at_eta(k, T, e)
            s.a+s.Z-1-log(s.Z)
        end for e in roots]
        roots[argmin(gibbs)]
    end
    st = _phase_data(T, eta, xx, p, k)
    tj = Jet(T, 1.0, 0.0)
    aT = _helmholtz(st.rho, _prepare(tj, xx, p)).d
    ar = R*T*st.a
    hr = R*T*(-T*aT+st.Z-1)
    sr = R*(-T*aT-st.a)
    srTP = sr+R*log(st.Z)
    gr = R*T*(st.a+st.Z-1-log(st.Z))
    lnphi = st.mu .- log(st.Z)
    ok = all(isfinite, (st.rho, st.Z, ar, hr, sr, srTP, gr)) &&
         all(isfinite, lnphi) &&
         abs(st.P-P) <= max(1e-6, 1e-8*P)
    (rho_mol_m3=st.rho,
     rho_mass_kg_m3=st.rho*sum(xx .* masses)*1e-3,
     Z=st.Z, Ares_J_mol=ar, Hres_J_mol=hr,
     Sres_J_mol_K=sr, Sres_TP_J_mol_K=srTP,
     Gres_J_mol=gr, lnphi=lnphi, phi=exp.(lnphi),
     converged=ok, P_Pa=st.P, packing_fraction=eta,
     dP_drho=R*T*st.slope,
     pressure_residual=(st.P-P)/P,
     density_root_count=length(roots), phase=phase,
     message=ok ? "converged" : "Nonfinite property or excessive pressure residual")
end

# Numerically stable logistic composition, retaining a small second
# component even when the first rounds to one.
function _composition(logodds)
    if logodds >= 0
        e = exp(-logodds)
        [1/(1+e), e/(1+e)]
    else
        e = exp(logodds)
        [e/(1+e), 1/(1+e)]
    end
end

function _bubble_eval(u, T, x, p, kL, active)
    all(isfinite, u) || return nothing
    -230 < u[1] < log(ETA_MAX) || return nothing
    -230 < u[2] < log(ETA_MAX) || return nothing
    if length(active) == 2
        abs(u[3]) < 690 || return nothing
    end
    etaL, etaV = exp(u[1]), exp(u[2])
    y = length(active) == 1 ? copy(x) : _composition(u[3])
    kV = _prepare(T, y, p)
    rhoL = etaL/_eta_per_rho(kL)
    rhoV = etaV/_eta_per_rho(kV)
    rhoL > 1.0001*rhoV || return nothing
    l = _phase_data(T, etaL, x, p, kL)
    v = _phase_data(T, etaV, y, p, kV)
    all(isfinite, l.mu) && all(isfinite, v.mu) || return nothing
    all(isfinite, (l.P, v.P, l.slope, v.slope)) || return nothing
    f = Float64[(l.P-v.P)/(R*T*sqrt(rhoL)*sqrt(rhoV))]
    density_log_ratio = log(rhoL)-log(rhoV)
    for i in active
        push!(f, density_log_ratio+log(x[i])-log(y[i])+l.mu[i]-v.mu[i])
    end
    all(isfinite, f) || return nothing
    (f=f, l=l, v=v, y=y, etaL=etaL, etaV=etaV, kV=kV)
end

function _bubble_acceptable(e)
    e === nothing && return false
    e.l.P > 0 && e.v.P > 0 || return false
    e.l.slope > 0 && e.v.slope > 0 || return false
    e.l.rho > 1.0002*e.v.rho || return false
    abs(e.l.P-e.v.P)/max(e.l.P, e.v.P) < 5e-8 || return false
    maximum(abs, e.f[2:end]) < 5e-8
end

# Simultaneous pressure and chemical-potential equalities in logarithmic
# density variables. The EOS derivatives are jets; only this small outer
# nonlinear system uses finite-difference Jacobians.
function _bubble_newton(u0, T, x, p, kL, active)
    u = copy(u0)
    e = _bubble_eval(u, T, x, p, kL, active)
    e === nothing && return nothing
    n = length(u)
    for iteration in 1:100
        if _bubble_acceptable(e)
            return (solution=e, iterations=iteration)
        end
        f = e.f
        merit = sum(abs2, f)
        J = zeros(n, n)
        for j in 1:n
            h = 3e-6*(1+abs(u[j]))
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            ep = _bubble_eval(up, T, x, p, kL, active)
            em = _bubble_eval(um, T, x, p, kL, active)
            if ep !== nothing && em !== nothing
                J[:,j] = (ep.f-em.f)/(2*h)
            elseif ep !== nothing
                J[:,j] = (ep.f-f)/h
            elseif em !== nothing
                J[:,j] = (f-em.f)/h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        accepted = false
        for damping in (0.0, 1e-6, 1e-3, 0.1)
            step = try
                if damping == 0
                    J \ (-f)
                else
                    (transpose(J)*J+damping*I) \ (-transpose(J)*f)
                end
            catch err
                if err isa SingularException || err isa PosDefException
                    continue
                end
                rethrow()
            end
            all(isfinite, step) || continue
            largest = maximum(abs, step)
            largest > 1.5 && (step .*= 1.5/largest)
            fraction = 1.0
            for backtrack in 1:20
                trial_u = u+fraction*step
                trial = _bubble_eval(trial_u, T, x, p, kL, active)
                if trial !== nothing &&
                   sum(abs2, trial.f) < merit*(1-1e-4*fraction)
                    u, e = trial_u, trial
                    accepted = true
                    break
                end
                fraction *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    _bubble_acceptable(e) ? (solution=e, iterations=100) : nothing
end

function _bubble_failure(message)
    (P_Pa=NaN, y_vapor=[NaN, NaN],
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

function _bubble_result(result, T, x, p, kL)
    result === nothing && return nothing
    e = result.solution
    pressure = (e.l.P+e.v.P)/2
    # Verify the branch assignment independently using pressure roots.
    lr = _stable_roots(kL, T, pressure)
    vr = _stable_roots(e.kV, T, pressure)
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    abs(last(lr)-e.etaL) <= 2e-6*max(e.etaL, 0.01) || return nothing
    abs(first(vr)-e.etaV) <= 2e-6*max(e.etaV, 0.01) || return nothing
    y = e.y/sum(e.y)
    (P_Pa=pressure, y_vapor=y,
     rho_liquid_mol_m3=e.l.rho, rho_vapor_mol_m3=e.v.rho,
     converged=true,
     pressure_residual_liquid=(e.l.P-pressure)/pressure,
     pressure_residual_vapor=(e.v.P-pressure)/pressure,
     log_fugacity_residual=copy(e.f[2:end]),
     iterations=result.iterations, message="converged")
end

function _bubble_seed(etaL, etaV, y, active)
    if length(active) == 1
        [log(etaL), log(etaV)]
    else
        [log(etaL), log(etaV), log(y[1])-log(y[2])]
    end
end

"""
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Binary isothermal bubble point from pressure and component fugacity
equalities. Pure endpoints are supported. A failed search returns
converged=false; it is not asserted to prove absence of equilibrium.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter sets"))
    _masses(molar_mass_g_mol, 2)
    active = findall(>(0), x)
    kL = _prepare(T, x, p)
    cL = _eta_per_rho(kL)

    # Low-pressure liquid roots and generic packing fractions provide
    # parameter-based starts without critical constants or reference cases.
    dense_seeds = Float64[]
    low_roots = _stable_roots(kL, T, R*T/cL*1e-7)
    if !isempty(low_roots) && last(low_roots) > 0.08
        push!(dense_seeds, last(low_roots))
    end
    append!(dense_seeds, [0.35, 0.45, 0.25, 0.55])
    unique!(dense_seeds)

    for etaL in dense_seeds
        liquid = _phase_data(T, etaL, x, p, kL)
        all(isfinite, liquid.mu) || continue
        logw = [log(liquid.rho)+log(x[i])+liquid.mu[i] for i in active]
        largest = maximum(logw)
        logtotal = largest+log(sum(exp(w-largest) for w in logw))
        y = if length(active) == 1
            copy(x)
        else
            _composition(clamp(logw[1]-logw[2], -100.0, 100.0))
        end
        cV = _eta_per_rho(_prepare(T, y, p))
        upper_etaV = min(0.18, 0.65*liquid.rho*cV)
        upper_etaV > 1e-12 || continue
        ideal_etaV = exp(clamp(logtotal, -200.0, 200.0))*cV
        for factor in (1.0, 0.3, 2.0)
            etaV = clamp(factor*ideal_etaV, 1e-12, upper_etaV)
            seed = _bubble_seed(etaL, etaV, y, active)
            trial = _bubble_newton(seed, T, x, p, kL, active)
            answer = _bubble_result(trial, T, x, p, kL)
            answer !== nothing && return answer
        end
    end

    # Broader starts also cover reversed component order and poor
    # ideal-vapor estimates for highly compressed incipient vapor.
    yseeds = length(active) == 1 ? [copy(x)] :
             [[v, 1-v] for v in (0.98, 0.8, 0.5, 0.2, 0.02)]
    for etaL in (0.35, 0.45), y in yseeds, etaV in (0.003, 0.03, 0.10)
        seed = _bubble_seed(etaL, etaV, y, active)
        trial = _bubble_newton(seed, T, x, p, kL, active)
        answer = _bubble_result(trial, T, x, p, kL)
        answer !== nothing && return answer
    end
    _bubble_failure("No distinct stable vapor/liquid equilibrium was resolved")
end

end