# Gross and Sadowski (2001), Table 1. Rows are parameter families
# 0, 1, 2 and columns correspond to polynomial powers 0 through 6.
const UA = [
    0.9105631445 0.6361281449 2.6861347891 -26.547362491 97.759208784 -159.59154087 91.297774084
   -0.3084016918 0.1860531159 -2.5030047259 21.419793629 -65.255885330 83.318680481 -33.746922930
   -0.0906148351 0.4527842806 0.5962700728 -1.7241829131 -4.1302112531 13.776631870 -8.6728470368
]

const UB = [
    0.7240946941 2.2382791861 -4.0025849485 -21.003576815 26.855641363 206.55133841 -355.60235612
   -0.5755498075 0.6995095521 3.8925673390 -17.215471648 192.67226447 -161.82646165 -165.20769346
    0.0976883116 -0.2557574982 -9.1558561530 20.642075974 -38.804430052 93.626774077 -29.666905585
]

univ_cst(q::NamedTuple) = (converged=true, a=copy(UA), b=copy(UB))

struct Fluid
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    a::Matrix{Float64}
    slope::Matrix{Float64}
    avog::Float64
    rp::Float64
    ra::Float64
end

function _fluid(m, sigma, epsilon, mass, kij; slope=nothing, native=false)
    mm = _vec(m, "m")
    ss = _vec(sigma, "sigma_A")
    ee = _vec(epsilon, "epsilon_K")
    mw = _vec(mass, "molar mass")
    n = length(mm)
    _require(n > 0 && length(ss) == length(ee) == length(mw) == n,
             "all component parameter vectors must have equal, positive length")
    for w in (mm,ss,ee,mw)
        _require(all(t -> t > 0, w), "component parameters and molar masses must be positive")
    end
    a = _matrix(kij, n, "kij")
    b = isnothing(slope) ? zeros(n,n) : _matrix(slope,n,"interaction slope")
    return Fluid(mm,ss,ee,mw,a,b,
                 native ? Navo : N_A,
                 native ? kB*Navo : R,
                 native ? R_gas : R)
end

function _explicit(m, sigma, epsilon, mass_g, kij)
    mass = _vec(mass_g, "molar_mass_g_mol") ./ 1000
    return _fluid(m,sigma,epsilon,mass,kij)
end

function _fixed_interactions(f::Fluid, T)
    return Fluid(f.m,f.sigma,f.epsilon,f.mass,f.a .+ T .* f.slope,
                 zeros(size(f.a)),f.avog,f.rp,f.ra)
end

# The expressions below are analytic in T and x. No conjugation is
# allowed in the sums, since the imaginary part carries a derivative.
function _prepare(f::Fluid, T, x)
    m = f.m
    d = f.sigma .* (1 .- 0.12 .* exp.((-3 .* f.epsilon) ./ T))
    xm = x .* m
    s0 = sum(xm)
    s1 = sum(xm .* d)
    s2 = sum(xm .* d.^2)
    s3 = sum(xm .* d.^3)
    # eta = c * molar density in mol/m^3
    c = (pi/6) * f.avog * 1.0e-30 * s3
    B = s1*s2/(s0*s3)
    C = s2^3/(s0*s3^2)
    # g_ii = (1+t_i)(1+2t_i)/(1-eta)
    # t_i = contact_i*eta/(1-eta)
    contact = d .* (s2/(2*s3))
    chains = x .* (m .- 1)
    u = (s0-1)/s0
    v = u*(s0-2)/s0
    aa = ntuple(j -> UA[1,j]+u*UA[2,j]+v*UA[3,j], 7)
    bb = ntuple(j -> UB[1,j]+u*UB[2,j]+v*UB[3,j], 7)
    e1 = zero(s3 + T)
    e2 = zero(s3 + T)
    for i in eachindex(x), j in eachindex(x)
        sig = (f.sigma[i]+f.sigma[j])/2
        epsij = sqrt(f.epsilon[i]*f.epsilon[j]) *
                (1-f.a[i,j]-T*f.slope[i,j])/T
        weight = xm[i]*xm[j]*sig^3
        e1 += weight*epsij
        e2 += weight*epsij^2
    end
    # pi*rho_number / eta = 6/s3 in angstrom units.
    return (c=c, mbar=s0, B=B, C=C, contact=contact, chains=chains,
            aa=aa, bb=bb, e1=6*e1/s3, e2=6*s0*e2/s3)
end

# Return I and derivative of eta*I by Horner evaluation.
@inline function _integral(coef, eta)
    val = coef[7] + zero(eta)
    der = 7*val
    for j in 6:-1:1
        val = val*eta + coef[j]
        der = der*eta + j*coef[j]
    end
    return val, der
end

@inline function _compress(m, eta)
    w = 1-eta
    z = 2-eta
    p = (8*eta-2*eta^2)/w^4
    q = (20*eta-27*eta^2+12*eta^3-2*eta^4)/(w*z)^2
    c1 = inv(1+m*p+(1-m)*q)
    dp = (-4*eta^2+20*eta+8)/w^5
    dq = (2*eta^3+12*eta^2-48*eta+40)/(w*z)^3
    c2 = -c1^2*(m*dp+(1-m)*dq)
    return c1,c2
end

# Dimensionless residual Helmholtz energy Ares/(RT).
# Factoring powers of eta removes apparent zero-density singularities.
function _helm(s, eta)
    w = 1-eta
    lw = log1p(-eta)
    hs = 3*s.B*eta/w + s.C*eta/w^2 + (s.C-1)*lw
    hc = s.mbar*hs
    for i in eachindex(s.chains)
        t = s.contact[i]*eta/w
        hc -= s.chains[i]*(log1p(t)+log1p(2*t)-lw)
    end
    i1,_ = _integral(s.aa,eta)
    i2,_ = _integral(s.bb,eta)
    c1,_ = _compress(s.mbar,eta)
    return hc - 2*eta*s.e1*i1 - eta*s.e2*c1*i2
end

# A.24-A.31, with the reciprocal in the definition of C1.
function _Z(s, eta)
    w = 1-eta
    hs = eta/w + 3*s.B*eta/w^2 + s.C*eta^2*(3-eta)/w^3
    hc = s.mbar*hs
    for i in eachindex(s.chains)
        t = s.contact[i]*eta/w
        hc -= s.chains[i]*(eta+t/(1+t)+2*t/(1+2*t))/w
    end
    _,d1 = _integral(s.aa,eta)
    i2,d2 = _integral(s.bb,eta)
    c1,c2 = _compress(s.mbar,eta)
    disp = -2*eta*s.e1*d1 - eta*s.e2*(c1*d2+c2*eta*i2)
    return 1+hc+disp
end

_red(s, eta) = eta*_Z(s,eta)
_slope(s, eta) = imag(_red(s,complex(eta,CS)))/CS

function _checketa(eta)
    _require(isfinite(eta) && 0 < eta <= ETA_MAX,
             "packing fraction must be positive and no greater than pi/(3sqrt(2))")
end

# A.33 with unconstrained composition partial derivatives at fixed
# number density. Differentiating A.4 includes the explicit chain
# coefficient derivative omitted from the printed A.35.
function _chemical(f, T, x, rho, s, Z, ar)
    n = length(x)
    dx = zeros(n)
    xc = ComplexF64.(x)
    for k in 1:n
        xc[k] = complex(x[k],CS)
        sc = _prepare(f,T,xc)
        dx[k] = imag(_helm(sc,sc.c*rho))/CS
        xc[k] = complex(x[k],0.0)
    end
    return dx .+ (ar+Z-1-sum(x .* dx))
end

function _temperature_derivative(f,T,x,rho)
    h = CS*T
    st = _prepare(f,complex(T,h),x)
    return imag(_helm(st,st.c*rho))/h
end

function _raw(f,T,x,rho,s=_prepare(f,T,x))
    eta = s.c*rho
    _checketa(eta)
    Z = _Z(s,eta)
    ar = _helm(s,eta)
    P = rho*f.rp*T*Z
    if !all(isfinite, (Z,ar,P))
        throw(SolveFailure("nonfinite equation-of-state result"))
    end
    return (P=P, Z=Z, ar=ar, A=ar*f.ra*T, rho=rho, eta=eta)
end

function _bisect(fn, lo, hi; maxiter=140)
    a,b = Float64(lo),Float64(hi)
    fa,fb = fn(a),fn(b)
    isfinite(fa) && isfinite(fb) || throw(SolveFailure("nonfinite root bracket"))
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) || throw(SolveFailure("root is not bracketed"))
    for iteration in 1:maxiter
        mid = a+(b-a)/2
        if mid == a || mid == b
            return abs(fa) < abs(fb) ? a : b
        end
        fm = fn(mid)
        isfinite(fm) || throw(SolveFailure("nonfinite root residual"))
        fm == 0 && return mid
        if signbit(fm) == signbit(fa)
            a,fa = mid,fm
        else
            b,fb = mid,fm
        end
        if b-a <= 5e-15*max(abs(a),abs(b),1e-25)
            return abs(fa) < abs(fb) ? a : b
        end
    end
    throw(SolveFailure("bisection iteration limit reached"))
end

function _minimum_slope(s,a,b)
    # Golden-section refinement detects narrow negative-slope regions
    # close to the critical temperature.
    ratio = (sqrt(5.0)-1)/2
    c = b-ratio*(b-a)
    d = a+ratio*(b-a)
    fc,fd = _slope(s,c),_slope(s,d)
    for k in 1:45
        if fc < fd
            b,d,fd = d,c,fc
            c = b-ratio*(b-a)
            fc = _slope(s,c)
        else
            a,c,fc = c,d,fd
            d = a+ratio*(b-a)
            fd = _slope(s,d)
        end
    end
    return fc < fd ? c : d
end

function _turns(s)
    # Spinodals partition the isotherm into monotone intervals.
    grid = Float64[0.0]
    for j in -28:-9
        push!(grid, 2.0^j)
    end
    for j in 1:192
        push!(grid, ETA_MAX*j/192)
    end
    vals = [_slope(s,e) for e in grid]
    all(isfinite,vals) || throw(SolveFailure("nonfinite isotherm slope"))
    extra = Float64[]
    for i in 2:length(grid)-1
        if vals[i] >= 0 && vals[i] <= vals[i-1] && vals[i] < vals[i+1]
            e = _minimum_slope(s,grid[i-1],grid[i+1])
            if _slope(s,e) < 0
                push!(extra,e)
            end
        end
    end
    if !isempty(extra)
        append!(grid,extra)
        sort!(grid)
        vals = [_slope(s,e) for e in grid]
    end
    turns = Float64[]
    for i in 1:length(grid)-1
        if vals[i] == 0
            push!(turns,grid[i])
        elseif signbit(vals[i]) != signbit(vals[i+1]) && vals[i+1] != 0
            push!(turns,_bisect(e -> _slope(s,e),grid[i],grid[i+1]))
        end
    end
    return turns
end

function _density_roots(s, target)
    bounds = vcat(0.0,_turns(s),ETA_MAX)
    roots = Float64[]
    for j in 1:length(bounds)-1
        a,b = bounds[j],bounds[j+1]
        _slope(s,(a+b)/2) > 0 || continue
        pa,pb = _red(s,a),_red(s,b)
        if pa <= target <= pb
            e = _bisect(t -> _red(s,t)-target,a,b)
            if e > 0 && _slope(s,e) >= -1e-10
                if isempty(roots) || abs(e-roots[end]) > 1e-12*e
                    push!(roots,e)
                end
            end
        end
    end
    isempty(roots) && throw(SolveFailure("no mechanically admissible density root within the packing limit"))
    return roots
end

function _ptroot(f,T,P,x,phase)
    s = _prepare(f,T,x)
    target = P*s.c/(f.rp*T)
    isfinite(target) && target > 0 || throw(SolveFailure("invalid reduced pressure"))
    roots = _density_roots(s,target)
    if phase == "liquid"
        e = roots[end]
    elseif phase == "vapor"
        e = roots[1]
    else
        gs = [begin
            z = target/t
            _helm(s,t)+z-1-log(z)
        end for t in roots]
        e = roots[argmin(gs)]
    end
    rho = e/s.c
    z = target/e
    err = abs(_red(s,e)-target)
    err <= max(2e-9*target,5e-14*e*max(1.0,abs(_slope(s,e)))) ||
        throw(SolveFailure("density root failed the pressure residual check"))
    return (s=s, rho=rho, eta=e, Z=z, ar=_helm(s,e), roots=roots)
end

function _state(f,T,P,x,phase)
    r = _ptroot(f,T,P,x,phase)
    mu = _chemical(f,T,x,r.rho,r.s,r.Z,r.ar)
    lp = mu .- log(r.Z)
    dadt = _temperature_derivative(f,T,x,r.rho)
    hrt = -T*dadt+r.Z-1
    sv = -T*dadt-r.ar
    sp = sv+log(r.Z)
    mass = sum(x .* f.mass)
    if !all(isfinite,mu) || !all(isfinite,lp) ||
        !all(isfinite,(r.rho,r.Z,r.ar,hrt,sv,sp))
        throw(SolveFailure("nonfinite state function"))
    end
    return (converged=true, T_K=T, P_Pa=P, rho_mol_m3=r.rho,
            rho_kg_m3=r.rho*mass, Z=r.Z, eta=r.eta,
            Ares_J_mol=f.ra*T*r.ar, Hres_J_mol=f.ra*T*hrt,
            Sres_J_mol_K=f.ra*sv, Sres_PT_J_mol_K=f.ra*sp,
            Gres_J_mol=f.ra*T*(r.ar+r.Z-1-log(r.Z)),
            lnphi=lp, phi=exp.(lp), muskT_k=mu,
            hres_RT=hrt, ares_RT=r.ar, phase=phase,
            density_roots_mol_m3=r.roots ./ r.s.c)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Homogeneous non-associating PC-SAFT state. Entropy in Sres_J_mol_K
uses the same-volume ideal gas reference. Sres_PT_J_mol_K uses the
same-pressure reference of Gross and Sadowski A.48.
"""
function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    T = _positive(T_K,"T_K")
    P = _positive(P_Pa,"P_Pa")
    f = _explicit(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    z = _composition(x,length(f.m))
    ph = _phase(phase)
    return _safe(() -> _state(f,T,P,z,ph))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate pressure and residual Helmholtz energy directly, including
metastable or mechanically unstable points of the analytic isotherm.
"""
function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    T = _positive(T_K,"T_K")
    rho = _positive(rho_mol_m3,"rho_mol_m3")
    mm = _vec(m,"m")
    f = _fluid(mm,sigma_A,epsilon_K,ones(length(mm)),kij)
    z = _composition(x,length(mm))
    return _safe() do
        s = _prepare(f,T,z)
        r = _raw(f,T,z,rho,s)
        return (converged=true,P_Pa=r.P,Z=r.Z,Ares_J_mol=r.A,
                rho_mol_m3=rho,eta=r.eta,
                mechanically_stable=_slope(s,r.eta)>0)
    end
end

# Supplementary correlation from Appendix B, individual n-alkanes.
function alkane_parameters(q::NamedTuple)
    M = _positive(q.molar_mass_g_mol,"molar_mass_g_mol")
    _require(M >= 16.043, "Appendix B correlation starts at methane")
    u = (M-16.043)/M
    v = u*(M-2*16.043)/M
    sigma = 3.7039-0.3226*u+0.6907*v
    ratio = 0.06233-0.02236*u-0.01563*v
    energy = 150.03+80.68*u+38.96*v
    return (converged=true, sigma_A=sigma, m=M*ratio,
            m_over_M=ratio, epsilon_K=energy)
end