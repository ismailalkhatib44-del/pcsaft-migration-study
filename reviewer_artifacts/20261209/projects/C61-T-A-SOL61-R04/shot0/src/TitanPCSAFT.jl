module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_PER_A3 = N_A * 1e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_SCAN_MAX = ETA_LIMIT * (1.0 - 1e-10)

# Gross and Sadowski (2001), Table 1, in ascending polynomial order.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585)

# A scalar forward derivative. It is private, allocation-free, and used to
# differentiate the same Helmholtz expression with respect to T, x, and eta.
struct _D <: Number
    v::Float64
    d::Float64
end
Base.zero(::Type{_D}) = _D(0.0, 0.0)
Base.zero(::_D) = _D(0.0, 0.0)
Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d + b.d)
Base.:+(a::_D, b::Real) = _D(a.v + b, a.d)
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, -a.d)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d - b.d)
Base.:-(a::_D, b::Real) = _D(a.v - b, a.d)
Base.:-(a::Real, b::_D) = _D(a - b.v, -b.d)
Base.:*(a::_D, b::_D) = _D(a.v*b.v, a.d*b.v + a.v*b.d)
Base.:*(a::_D, b::Real) = _D(a.v*b, a.d*b)
Base.:*(a::Real, b::_D) = b*a
Base.:/(a::_D, b::_D) = _D(a.v/b.v, (a.d - (a.v/b.v)*b.d)/b.v)
Base.:/(a::_D, b::Real) = _D(a.v/b, a.d/b)
Base.:/(a::Real, b::_D) = _D(a/b.v, -(a/b.v)*b.d/b.v)
function Base.:^(a::_D, n::Integer)
    n == 0 && return _D(1.0, 0.0)
    return _D(a.v^n, n*a.v^(n-1)*a.d)
end
function Base.exp(a::_D)
    v = exp(a.v)
    return _D(v, v*a.d)
end
Base.log(a::_D) = _D(log(a.v), a.d/a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d/(1.0+a.v))

struct _Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$label must contain finite values"))
    return a
end

function _positive(v, label)
    a = Float64(v)
    isfinite(a) && a > 0 || throw(ArgumentError("$label must be finite and positive"))
    return a
end

function _inputs(x, m, sigma, epsilon, kij)
    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(xv)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == length(sv) == length(ev) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(t -> t >= 0, xv) || throw(ArgumentError("mole fractions must be nonnegative"))
    abs(sum(xv) - 1.0) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sum(xv)
    all(t -> t > 0, mv) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t >= 0, ev) || throw(ArgumentError("epsilon_K must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    K = Float64.(Matrix(kij))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(K[i,i]) <= 1e-12 || throw(ArgumentError("kij diagonal must be zero"))
        K[i,i] = 0.0
        for j in 1:i-1
            abs(K[i,j] - K[j,i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            K[i,j] = K[j,i] = (K[i,j] + K[j,i])/2.0
        end
    end
    return xv, _Parameters(mv, sv, ev, K)
end

function _masses(v, n)
    a = _vector(v, "molar_mass_g_mol")
    length(a) == n || throw(ArgumentError("molar mass vector has the wrong length"))
    all(t -> t > 0, a) || throw(ArgumentError("molar masses must be positive"))
    return a
end

# This context can contain Float64 or _D quantities. Composition derivatives
# deliberately do not impose sum(x)=1 internally (Gross A.33).
function _context(T, x, p::_Parameters)
    n = length(x)
    d = [p.sigma[i]*(1.0 - 0.12*exp(-3.0*p.epsilon[i]/T)) for i in 1:n]
    s0 = zero(T + x[1])
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    s3 = zero(T + x[1])
    for i in 1:n
        xm = x[i]*p.m[i]
        s0 += xm
        s1 += xm*d[i]
        s2 += xm*d[i]^2
        s3 += xm*d[i]^3
    end
    f = (s0 - 1.0)/s0
    h = f*(s0 - 2.0)/s0
    a = [A0[k] + f*A1[k] + h*A2[k] for k in 1:7]
    b = [B0[k] + f*B1[k] + h*B2[k] for k in 1:7]
    e1 = zero(T + x[1])
    e2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j])/2.0
        eij = sqrt(p.epsilon[i]*p.epsilon[j])*(1.0 - p.kij[i,j])/T
        w = x[i]*x[j]*p.m[i]*p.m[j]*sij^3
        e1 += w*eij
        e2 += w*eij^2
    end
    return (mbar=s0, s0=s0, s1=s1, s2=s2, s3=s3, d=d,
            chain=[x[i]*(p.m[i]-1.0) for i in 1:n],
            a=a, b=b, e1=e1, e2=e2,
            rhoscale=6.0/(pi*s3*NUMBER_PER_A3))
end

# Gross A.4, A.6, A.7, A.10, A.11, A.25--A.31.
# Moment ratios remove all divisions by density, making eta=0 well defined.
function _at_eta(eta, c)
    q = 1.0 - eta
    z2 = eta*c.s2/c.s3
    r12 = c.s1*c.s2/(c.s0*c.s3)
    r23 = c.s2^3/(c.s0*c.s3^2)
    ahs = 3.0*eta*r12/q + eta*r23/q^2 + (r23-1.0)*log1p(-eta)
    zhs = eta/q + 3.0*eta*r12/q^2 + eta^2*r23*(3.0-eta)/q^3
    ahc = c.mbar*ahs
    zhc = c.mbar*zhs
    for i in eachindex(c.d)
        delta = c.d[i]/2.0
        gm1 = eta/q + 3.0*delta*z2/q^2 + 2.0*delta^2*z2^2/q^3
        rdg = eta/q^2 +
              delta*(3.0*z2/q^2 + 6.0*z2*eta/q^3) +
              delta^2*(4.0*z2^2/q^3 + 6.0*z2^2*eta/q^4)
        ahc -= c.chain[i]*log1p(gm1)
        zhc -= c.chain[i]*rdg/(1.0+gm1)
    end
    I1 = zero(eta + c.mbar)
    I2 = zero(eta + c.mbar)
    J1 = zero(eta + c.mbar)
    J2 = zero(eta + c.mbar)
    for k in 7:-1:1
        I1 = I1*eta + c.a[k]
        I2 = I2*eta + c.b[k]
        J1 = J1*eta + k*c.a[k]
        J2 = J2*eta + k*c.b[k]
    end
    F = (8.0*eta - 2.0*eta^2)/q^4
    G = (20.0*eta - 27.0*eta^2 + 12.0*eta^3 - 2.0*eta^4)/
        (q^2*(2.0-eta)^2)
    C1 = 1.0/(1.0 + c.mbar*F + (1.0-c.mbar)*G)
    C2 = -C1^2 * (c.mbar*(-4.0*eta^2+20.0*eta+8.0)/q^5 +
          (1.0-c.mbar)*(2.0*eta^3+12.0*eta^2-48.0*eta+40.0)/
          (q^3*(2.0-eta)^3))
    number_density = 6.0*eta/(pi*c.s3)
    adisp = -2.0*pi*number_density*I1*c.e1 -
             pi*number_density*c.mbar*C1*I2*c.e2
    zdisp = -2.0*pi*number_density*J1*c.e1 -
             pi*number_density*c.mbar*(C1*J2+C2*eta*I2)*c.e2
    return (a=ahc+adisp, Z=1.0+zhc+zdisp)
end

function _check_eta(eta)
    isfinite(eta) && 0.0 <= eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction must be in [0, pi/(3sqrt(2)))"))
end

function _pressure(c, T, eta)
    return R*T*c.rhoscale*eta*_at_eta(eta, c).Z
end

function _pressure_slope(c, T, eta)
    e = _D(eta, 1.0)
    v = e*_at_eta(e, c).Z
    scale = R*T*c.rhoscale
    return v.v*scale, v.d*scale
end

function _slope(c, eta)
    e = _D(eta, 1.0)
    return (e*_at_eta(e, c).Z).d
end

function _bisect(f, lo, hi)
    fl, fh = f(lo), f(hi)
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    signbit(fl) != signbit(fh) || error("root is not bracketed")
    for _ in 1:90
        mid = (lo+hi)/2.0
        fm = f(mid)
        isfinite(fm) || error("nonfinite value during root refinement")
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi = mid
        end
        hi-lo <= 8.0*eps(Float64)*max(abs(mid), 1e-8) && return (lo+hi)/2.0
    end
    return (lo+hi)/2.0
end

# Separate monotonic density intervals at mechanical spinodals. Logarithmic
# and linear sampling cover dilute gases and condensed phases respectively.
function _cuts(c)
    grid = vcat(0.0,
                exp.(range(log(1e-12), log(0.05), length=140)),
                collect(range(0.05, ETA_SCAN_MAX, length=451)))
    cuts = [0.0]
    previous_eta = grid[1]
    previous_slope = _slope(c, previous_eta)
    for eta in grid[2:end]
        slope = _slope(c, eta)
        isfinite(slope) || error("nonfinite mechanical derivative")
        if slope == 0.0
            eta > cuts[end] + 1e-12 && push!(cuts, eta)
        elseif previous_slope != 0.0 && signbit(slope) != signbit(previous_slope)
            root = _bisect(e -> _slope(c, e), previous_eta, eta)
            root > cuts[end] + 1e-12 && push!(cuts, root)
        end
        previous_eta, previous_slope = eta, slope
    end
    push!(cuts, ETA_SCAN_MAX)
    return cuts
end

function _density_root(c, T, P, lo, hi)
    fl = _pressure(c, T, lo)-P
    fh = _pressure(c, T, hi)-P
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    signbit(fl) != signbit(fh) || error("pressure root is not bracketed")
    eta = (lo+hi)/2.0
    for _ in 1:100
        pressure, slope = _pressure_slope(c, T, eta)
        f = pressure-P
        abs(f) <= max(2e-11*P, 1e-6) && return eta
        if signbit(f) == signbit(fl)
            lo, fl = eta, f
        else
            hi = eta
        end
        hi-lo <= 2e-13*max(abs(eta), 1e-16) && return (lo+hi)/2.0
        candidate = eta - f/slope
        # Keeping Newton away from bracket endpoints also prevents stagnation.
        margin = 0.02*(hi-lo)
        if !isfinite(candidate) || !(lo+margin < candidate < hi-margin)
            candidate = (lo+hi)/2.0
        end
        eta = candidate
    end
    error("density refinement did not converge")
end

function _root_etas(c, T, P, cuts)
    roots = Float64[]
    for j in 1:length(cuts)-1
        lo, hi = cuts[j], cuts[j+1]
        fl = _pressure(c, T, lo)-P
        fh = _pressure(c, T, hi)-P
        isfinite(fl) && isfinite(fh) || error("nonfinite pressure on density interval")
        if fl == 0.0 || fh == 0.0 || signbit(fl) != signbit(fh)
            eta = _density_root(c, T, P, lo, hi)
            if eta > 0.0 && _slope(c, eta) > 0.0
                if isempty(roots) || abs(eta-roots[end]) > 1e-10*max(eta, 1e-12)
                    push!(roots, eta)
                end
            end
        end
    end
    sort!(roots)
    return roots
end

function _helmholtz(T, rho, x, p)
    c = _context(T, x, p)
    return _at_eta(rho/c.rhoscale, c).a
end

function _lnphi(T, rho, x, p, a, Z)
    Z > 0.0 || throw(DomainError(Z, "fugacity requires positive Z"))
    n = length(x)
    gx = Vector{Float64}(undef, n)
    for k in 1:n
        xd = [_D(x[i], i == k ? 1.0 : 0.0) for i in 1:n]
        gx[k] = _helmholtz(T, rho, xd, p).d
    end
    weighted = sum(x[i]*gx[i] for i in 1:n)
    mu = [a + Z-1.0 + gx[i]-weighted for i in 1:n]
    return mu .- log(Z), mu
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. Inputs and
outputs use SI, except sigma_A (angstrom). Zero density is the ideal limit.
Negative calculated pressures can occur on homogeneous metastable branches.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xv, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xv, p)
    eta = rho/c.rhoscale
    _check_eta(eta)
    v = _at_eta(eta, c)
    pressure = rho*R*T*v.Z
    ok = isfinite(pressure) && isfinite(v.Z) && isfinite(v.a)
    return (P_Pa=pressure, Z=v.Z, Ares_J_mol=R*T*v.a,
            rho_mol_m3=rho, eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "vapor", "liquid", or "stable". Vapor/liquid select the lowest/highest
mechanically stable density root. Stable minimizes homogeneous molar Gibbs
energy among these roots; it does not perform a mixture flash.

Sres_J_mol_K is residual entropy at equal T and density, as in the supplied
public table. Sres_PT_J_mol_K additionally gives the equal-T,P convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    xv, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xv))
    c = _context(T, xv, p)
    etas = _root_etas(c, T, P, _cuts(c))
    isempty(etas) && error("no mechanically stable density root within the packing domain")
    if phase == "vapor"
        eta = first(etas)
    elseif phase == "liquid"
        eta = last(etas)
    else
        energies = [begin
            v = _at_eta(e, c)
            v.a+v.Z-1.0-log(v.Z)
        end for e in etas]
        eta = etas[argmin(energies)]
    end
    rho = eta*c.rhoscale
    v = _at_eta(eta, c)
    aT = _helmholtz(_D(T, 1.0), rho, xv, p).d
    lnphi, mu = _lnphi(T, rho, xv, p, v.a, v.Z)
    A = R*T*v.a
    H = R*T*(-T*aT + v.Z-1.0)
    S = R*(-v.a-T*aT)
    pressure_residual = abs(rho*R*T*v.Z-P)/P
    ok = pressure_residual <= 1e-8 &&
         all(isfinite, (rho, v.Z, A, H, S)) && all(isfinite, lnphi)
    return (rho_mol_m3=rho,
            rho_kg_m3=rho*sum(xv .* masses)/1000.0,
            Z=v.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_PT_J_mol_K=S+R*log(v.Z),
            Gres_J_mol=R*T*(v.a+v.Z-1.0-log(v.Z)),
            lnphi=lnphi, phi=exp.(lnphi), mu_res_RT=mu,
            eta=eta, pressure_residual=pressure_residual,
            density_roots_mol_m3=etas .* c.rhoscale,
            converged=ok)
end

function _bubble_failure(reason)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, reason=reason)
end

function _logistic(v)
    if v >= 0.0
        q = exp(-v)
        return 1.0/(1.0+q)
    else
        q = exp(v)
        return q/(1.0+q)
    end
end

function _logadd(a, b)
    c = max(a, b)
    return c + log(exp(a-c)+exp(b-c))
end

# Bubble residuals use log(P) and log(y1/y2), preserving positive pressure
# and normalized vapor composition throughout every iteration.
function _bubble_eval(T, x, p, cl, cutl, u, v)
    abs(v) <= 30.0 || return nothing
    P = exp(u)
    isfinite(P) && P > 0.0 || return nothing
    y1 = _logistic(v)
    y = [y1, 1.0-y1]
    cv = _context(T, y, p)
    cutv = _cuts(cv)
    el = _root_etas(cl, T, P, cutl)
    ev = _root_etas(cv, T, P, cutv)
    isempty(el) && return nothing
    isempty(ev) && return nothing
    etal, etav = last(el), first(ev)
    # If a spinodal loop exists, do not substitute the opposite branch when
    # the requested condensed or dilute root has disappeared.
    length(cutl) > 2 && etal < cutl[end-1] && return nothing
    length(cutv) > 2 && etav > cutv[2] && return nothing
    rhol, rhov = etal*cl.rhoscale, etav*cv.rhoscale
    rhol > rhov*1.001 || return nothing
    vl, vv = _at_eta(etal, cl), _at_eta(etav, cv)
    vl.Z > 0.0 && vv.Z > 0.0 || return nothing
    phil, _ = _lnphi(T, rhol, x, p, vl.a, vl.Z)
    phiv, _ = _lnphi(T, rhov, y, p, vv.a, vv.Z)
    r1 = log(x[1]) + phil[1] - log(y[1]) - phiv[1]
    r2 = log(x[2]) + phil[2] - log(y[2]) - phiv[2]
    all(isfinite, (r1, r2)) || return nothing
    return (r1=r1, r2=r2, P=P, y=y, rhol=rhol, rhov=rhov,
            pressure_residual_liquid=abs(rhol*R*T*vl.Z/P-1.0),
            pressure_residual_vapor=abs(rhov*R*T*vv.Z/P-1.0))
end

function _try_bubble_eval(args...)
    try
        return _bubble_eval(args...)
    catch e
        if e isa DomainError || e isa ErrorException
            return nothing
        end
        rethrow()
    end
end

_merit(s) = s.r1^2+s.r2^2

function _bubble_result(s, iterations)
    return (P_Pa=s.P, y_vapor=s.y,
            rho_liquid_mol_m3=s.rhol, rho_vapor_mol_m3=s.rhov,
            pressure_residual_liquid=s.pressure_residual_liquid,
            pressure_residual_vapor=s.pressure_residual_vapor,
            fugacity_log_residual=[s.r1, s.r2],
            iterations=iterations, converged=true)
end

function _bubble_newton(T, x, p, cl, cutl, u, v)
    eval = (a,b) -> _try_bubble_eval(T, x, p, cl, cutl, a, b)
    s = eval(u, v)
    s === nothing && return nothing
    for iteration in 1:60
        if max(abs(s.r1),abs(s.r2)) < 2e-9 &&
           max(s.pressure_residual_liquid, s.pressure_residual_vapor) < 1e-8
            return _bubble_result(s, iteration)
        end
        step = 2e-4
        up, um = eval(u+step,v), eval(u-step,v)
        vp, vm = eval(u,v+step), eval(u,v-step)
        if up !== nothing && um !== nothing
            j11, j21 = (up.r1-um.r1)/(2step), (up.r2-um.r2)/(2step)
        elseif up !== nothing
            j11, j21 = (up.r1-s.r1)/step, (up.r2-s.r2)/step
        elseif um !== nothing
            j11, j21 = (s.r1-um.r1)/step, (s.r2-um.r2)/step
        else
            j11, j21 = NaN, NaN
        end
        if vp !== nothing && vm !== nothing
            j12, j22 = (vp.r1-vm.r1)/(2step), (vp.r2-vm.r2)/(2step)
        elseif vp !== nothing
            j12, j22 = (vp.r1-s.r1)/step, (vp.r2-s.r2)/step
        elseif vm !== nothing
            j12, j22 = (s.r1-vm.r1)/step, (s.r2-vm.r2)/step
        else
            j12, j22 = NaN, NaN
        end
        determinant = j11*j22-j12*j21
        accepted = false
        if isfinite(determinant) && abs(determinant) > 1e-12
            du = (-s.r1*j22+j12*s.r2)/determinant
            dv = (-j11*s.r2+j21*s.r1)/determinant
            limiter = max(1.0, abs(du)/0.8, abs(dv)/2.0)
            du /= limiter
            dv /= limiter
            damping = 1.0
            for _ in 1:14
                trial = eval(u+damping*du, v+damping*dv)
                if trial !== nothing && _merit(trial) < _merit(s)
                    u += damping*du
                    v += damping*dv
                    s = trial
                    accepted = true
                    break
                end
                damping *= 0.5
            end
        end
        if !accepted
            # Fugacity successive substitution supplies a second direction
            # when Newton's local Jacobian or its branch crossing is unsuitable.
            du = _logadd(log(s.y[1])+s.r1, log(s.y[2])+s.r2)
            dv = s.r1-s.r2
            limiter = max(1.0, abs(du)/0.5, abs(dv)/1.5)
            du /= limiter
            dv /= limiter
            damping = 0.5
            for _ in 1:14
                trial = eval(u+damping*du, v+damping*dv)
                if trial !== nothing && _merit(trial) < _merit(s)
                    u += damping*du
                    v += damping*dv
                    s = trial
                    accepted = true
                    break
                end
                damping *= 0.5
            end
        end
        accepted || return nothing
    end
    return nothing
end

function _pure_bubble(T, x, p, c, cuts)
    length(cuts) >= 4 ||
        return _bubble_failure("no subcritical mechanical loop for the pure endpoint")
    pressures = [_pressure(c, T, e) for e in cuts[2:end-1]]
    upper = maximum(pressures)*(1.0-1e-9)
    lower = max(maximum([0.0, minimum(pressures)])*(1.0+1e-9),
                upper*1e-12)
    upper > lower > 0.0 ||
        return _bubble_failure("no positive two-phase pressure interval")
    function difference(u)
        P = exp(u)
        roots = _root_etas(c, T, P, cuts)
        length(roots) >= 2 || return nothing
        ev, el = first(roots), last(roots)
        vv, vl = _at_eta(ev,c), _at_eta(el,c)
        vv.Z > 0.0 && vl.Z > 0.0 || return nothing
        return vl.a+vl.Z-1.0-log(vl.Z) -
               (vv.a+vv.Z-1.0-log(vv.Z))
    end
    lastu, lastf = NaN, NaN
    bracket = nothing
    for u in range(log(lower), log(upper), length=100)
        f = difference(u)
        f === nothing && continue
        if isfinite(lastf) && (f == 0.0 || signbit(f) != signbit(lastf))
            bracket = (lastu, u)
            break
        end
        lastu, lastf = u, f
    end
    bracket === nothing &&
        return _bubble_failure("pure saturation fugacity equality was not bracketed")
    lo, hi = bracket
    fl = difference(lo)
    u = (lo+hi)/2.0
    for _ in 1:80
        u = (lo+hi)/2.0
        f = difference(u)
        f === nothing && return _bubble_failure("pure saturation branch disappeared")
        abs(f) < 2e-10 && break
        if signbit(f) == signbit(fl)
            lo, fl = u, f
        else
            hi = u
        end
    end
    P = exp(u)
    roots = _root_etas(c,T,P,cuts)
    el, ev = last(roots), first(roots)
    rhol, rhov = el*c.rhoscale, ev*c.rhoscale
    residual = difference(u)
    rhol > rhov*1.001 && residual !== nothing && abs(residual) < 2e-9 ||
        return _bubble_failure("pure saturation did not converge to distinct phases")
    return (P_Pa=P, y_vapor=copy(x),
            rho_liquid_mol_m3=rhol, rho_vapor_mol_m3=rhov,
            fugacity_log_residual=[residual, residual], converged=true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble point from equality of component fugacities.
Returns converged=false with a reason if a distinct two-phase solution cannot
be found. Binary pure endpoints are handled by a pure saturation calculation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)
    c = _context(T,x,p)
    cuts = _cuts(c)
    if x[1] == 0.0 || x[2] == 0.0
        return _pure_bubble(T,x,p,c,cuts)
    end

    # Only a parameter-based starting estimate. All final quantities come
    # from PC-SAFT pressure and fugacity equations, never from reference rows.
    logq = Float64[]
    for i in 1:2
        tc = max(p.epsilon[i]*(0.8+0.5*p.m[i]), 0.2*T)
        volume_scale = (pi/6.0)*NUMBER_PER_A3*p.m[i]*p.sigma[i]^3
        pc = 0.05*R*tc/volume_scale
        push!(logq, log(pc)+5.37*(1.0-tc/T))
    end
    l1, l2 = log(x[1])+logq[1], log(x[2])+logq[2]
    initial_u = _logadd(l1,l2)
    initial_v = clamp(l1-l2, -20.0, 20.0)
    for factor in (1.0, 0.5, 0.25, 0.1, 1.5, 2.0, 0.02, 4.0)
        result = _bubble_newton(T,x,p,c,cuts,
                                initial_u+log(factor), initial_v)
        result !== nothing && return result
    end
    for y in (0.98, 0.90, 0.70, 0.30, 0.10, 0.02)
        result = _bubble_newton(T,x,p,c,cuts,
                                initial_u+log(0.5), log(y/(1.0-y)))
        result !== nothing && return result
    end
    return _bubble_failure("no distinct bubble solution converged from the parameter-based starts")
end

end