# Gross and Sadowski (2001), Table 1. Columns correspond to powers 0:6.
const ACOEF = [
    0.9105631445  0.6361281449  2.6861347891 -26.547362491  97.759208784 -159.59154087  91.297774084
   -0.3084016918  0.1860531159 -2.5030047259  21.419793629 -65.255885330   83.318680481 -33.746922930
   -0.0906148351  0.4527842806  0.5962700728  -1.7241829131 -4.1302112531  13.776631870  -8.6728470368
]
const BCOEF = [
    0.7240946941  2.2382791861 -4.0025849485 -21.003576815  26.855641363  206.55133841 -355.60235612
   -0.5755498075  0.6995095521  3.8925673390 -17.215471648 192.67226447 -161.82646165 -165.20769346
    0.0976883116 -0.2557574982 -9.1558561530 20.642075974 -38.804430052 93.626774077 -29.666905585
]

univ_cst(q::NamedTuple) = (converged=true, a=copy(ACOEF), b=copy(BCOEF))

# All quantities in this structure except the input temperature and density
# conversion are in the molecular units of Appendix A.
struct Prepared{S}
    T::S
    x::Vector{S}
    mbar::S
    moment1::S
    moment2::S
    moment3::S
    B::S
    C::S
    contact::Vector{S}
    chain::Vector{S}
    aa::NTuple{7,S}
    bb::NTuple{7,S}
    E1::S
    E2::S
    volume::S
    units::Units
end

function _prepare(T, x, p::Parameters; frozen_k=nothing)
    S = promote_type(typeof(T), eltype(x), Float64)
    temp = convert(S,T)
    xx = Vector{S}(x)
    n = length(xx)
    d = Vector{S}(undef,n)
    chain = similar(d)
    s0 = zero(S)
    s1 = zero(S)
    s2 = zero(S)
    s3 = zero(S)
    for i in 1:n
        di = p.sigma[i] * (1 - 0.12 * exp(-3*p.epsilon[i]/temp))
        d[i] = di
        w = xx[i]*p.m[i]
        s0 += w
        s1 += w*di
        s2 += w*di^2
        s3 += w*di^3
        chain[i] = xx[i]*(p.m[i]-1)
    end
    contact = d .* (s2/(2*s3))
    u = (s0-1)/s0
    v = u*(s0-2)/s0
    aa = ntuple(i -> ACOEF[1,i]+u*ACOEF[2,i]+v*ACOEF[3,i], 7)
    bb = ntuple(i -> BCOEF[1,i]+u*BCOEF[2,i]+v*BCOEF[3,i], 7)
    e1 = zero(S)
    e2 = zero(S)
    for i in 1:n, j in 1:n
        k = frozen_k === nothing ? p.a[i,j]+1e-4*p.b[i,j]*temp : frozen_k[i,j]
        e = sqrt(p.epsilon[i]*p.epsilon[j])*(1-k)/temp
        s = (p.sigma[i]+p.sigma[j])/2
        w = xx[i]*xx[j]*p.m[i]*p.m[j]*s^3
        e1 += w*e
        e2 += w*e^2
    end
    return Prepared(temp,xx,s0,s1,s2,s3,s1*s2/(s0*s3),
                    s2^3/(s0*s3^2),contact,chain,aa,bb,e1,e2,
                    (pi/6)*p.units.number*s3,p.units)
end

# I and d(eta*I)/deta evaluated in the same Horner pass.
@inline function _integral(coeff, e)
    s = coeff[7]
    d = 7*coeff[7]
    for i in 6:-1:1
        s = s*e + coeff[i]
        d = d*e + i*coeff[i]
    end
    return s,d
end

@inline function _compressibility(c,e)
    t = 1-e
    h = 2-e
    m = c.mbar
    f = (8*e-2*e^2)/t^4
    g = (20*e-27*e^2+12*e^3-2*e^4)/(t*h)^2
    c1 = inv(1+m*f+(1-m)*g)
    c2 = -c1^2 * (m*(-4*e^2+20*e+8)/t^5 +
                    (1-m)*(2*e^3+12*e^2-48*e+40)/(t*h)^3)
    return c1,c2
end

# Factorization of A.7:
# g_ii = (1+v_i)(1+2v_i)/(1-eta), v_i = d_i*zeta2/(2*(1-eta)).
# This permits both low-density-safe logarithms and a short analytic Z.
@inline function _z(c,e)
    t = 1-e
    q = e/t
    zhs = q + 3*c.B*e/t^2 + c.C*e^2*(3-e)/t^3
    zhc = c.mbar*zhs
    for i in eachindex(c.chain)
        v = c.contact[i]*q
        zhc -= c.chain[i]*(q + v/t*(inv(1+v)+2/(1+2*v)))
    end
    _,di1 = _integral(c.aa,e)
    i2,di2 = _integral(c.bb,e)
    c1,c2 = _compressibility(c,e)
    number = 6*e/(pi*c.moment3)
    zd = -pi*number*(2*di1*c.E1+c.mbar*(c1*di2+c2*e*i2)*c.E2)
    return 1+zhc+zd
end

# A.3-A.19, dimensionless residual Helmholtz energy.
# Ratios of moments cancel the apparent singularities at zero density.
function _a(c,r)
    e = r*c.volume
    t = 1-e
    l = log1p(-e)
    ahs = 3*c.B*e/t + c.C*e/t^2 + (c.C-1)*l
    ahc = c.mbar*ahs
    for i in eachindex(c.chain)
        v = c.contact[i]*e/t
        ahc -= c.chain[i]*(log1p(v)+log1p(2*v)-l)
    end
    i1,_ = _integral(c.aa,e)
    i2,_ = _integral(c.bb,e)
    c1,_ = _compressibility(c,e)
    ad = -pi*r*c.units.number*(2*i1*c.E1+c.mbar*c1*i2*c.E2)
    return ahc+ad
end

function _check_eta(e)
    isfinite(e) && 0 < e <= ETA_MAX ||
        throw(ArgumentError("packing fraction must be in (0, pi/(3*sqrt(2))]"))
    return e
end

@inline _pressure(c,r) = r*c.units.pressure*c.T*_z(c,r*c.volume)
@inline _peta(c,e) = e*_z(c,e)*c.units.pressure*c.T/c.volume

# Complex-step differentiation of the analytic Helmholtz expression.
# The composition variables are independent and molar density stays fixed.
function _mu(c,r,p; frozen_k=nothing)
    x = c.x
    z = _z(c,r*c.volume)
    a = _a(c,r)
    h = 1e-20
    grad = zeros(length(x))
    xc = ComplexF64.(x)
    for i in eachindex(x)
        xc[i] += h*im
        cp = _prepare(c.T,xc,p; frozen_k=frozen_k)
        grad[i] = imag(_a(cp,r))/h
        xc[i] = x[i]
    end
    avg = sum(x .* grad)
    return a .+ (z-1) .+ grad .- avg
end

function _caloric(c,r,p; frozen_k=nothing)
    h = 1e-20*c.T
    ct = _prepare(complex(c.T,h),c.x,p; frozen_k=frozen_k)
    at = imag(_a(ct,r))/h
    a = _a(c,r)
    z = _z(c,r*c.volume)
    rt = c.units.energy*c.T
    hrt = -c.T*at+z-1
    srho = c.units.energy*(-c.T*at-a)
    sp = z > 0 ? srho+c.units.energy*log(z) : NaN
    return (Ares_J_mol=rt*a, Hres_J_mol=rt*hrt, Sres_J_mol_K=srho,
            Sres_PT_J_mol_K=sp, hres_RT=hrt, ares_reduced=a)
end

function _full(c,r,p; frozen_k=nothing, require_log=true)
    e = _check_eta(r*c.volume)
    z = _z(c,e)
    pressure = r*c.units.pressure*c.T*z
    isfinite(z) && isfinite(pressure) || throw(SolveError("nonfinite pressure"))
    require_log && z <= 0 && throw(SolveError("nonpositive Z prevents real fugacity"))
    mu = _mu(c,r,p; frozen_k=frozen_k)
    lp = z > 0 ? mu .- log(z) : fill(NaN,length(mu))
    cal = _caloric(c,r,p; frozen_k=frozen_k)
    all(isfinite,mu) && isfinite(cal.Ares_J_mol) &&
        isfinite(cal.Hres_J_mol) && isfinite(cal.Sres_J_mol_K) ||
        throw(SolveError("nonfinite thermodynamic property"))
    mw = isempty(p.mass) ? NaN : sum(c.x .* p.mass)
    return merge((converged=true, T_K=c.T, P_Pa=pressure,
                  rho_mol_m3=r, rho_kg_m3=r*mw, Z=z, eta=e,
                  muskT_k=mu, lnphi=lp, ln_phi_k=lp),cal)
end

function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    T = _positive(T_K,"T_K")
    r = _positive(rho_mol_m3,"rho_mol_m3")
    p = _parameters(m,sigma_A,epsilon_K,nothing,kij)
    xx = _composition(x,length(p.m))
    c = _prepare(T,xx,p)
    e = _check_eta(r*c.volume)
    z = _z(c,e)
    a = R*T*_a(c,r)
    pressure = r*R*T*z
    ok = all(isfinite,(pressure,z,a))
    return (converged=ok,P_Pa=pressure,Z=z,Ares_J_mol=a,eta=e,
            message=ok ? "" : "nonfinite pressure or energy")
end

# d(eta*Z)/deta, proportional to the isothermal pressure slope.
@inline function _slope(c,e)
    h = 1e-20
    u = complex(e,h)
    return imag(u*_z(c,u))/h
end

function _bisect(f,lo,hi; steps=100)
    fl = f(lo)
    fh = f(hi)
    isfinite(fl) && isfinite(fh) || throw(SolveError("nonfinite root bracket"))
    fl == 0 && return lo
    fh == 0 && return hi
    signbit(fl) != signbit(fh) || throw(SolveError("root is not bracketed"))
    for it in 1:steps
        mid = (lo+hi)/2
        (mid == lo || mid == hi) && break
        fm = f(mid)
        isfinite(fm) || throw(SolveError("nonfinite root residual"))
        fm == 0 && return mid
        if signbit(fm) == signbit(fl)
            lo,fl = mid,fm
        else
            hi,fh = mid,fm
        end
    end
    return abs(fl) < abs(fh) ? lo : hi
end

# Separate increasing branches at stationary points. A quadratic grid
# resolves dilute vapor extrema without imposing an ideal-gas starting root.
function _cuts(c)
    out = Float64[0.0]
    prev = 0.0
    fp = 1.0
    for j in 1:384
        e = ETA_MAX*(j/384)^2
        f = _slope(c,e)
        isfinite(f) || throw(SolveError("nonfinite pressure slope"))
        if f == 0
            push!(out,e)
        elseif fp != 0 && signbit(fp) != signbit(f)
            push!(out,_bisect(t -> _slope(c,t),prev,e; steps=65))
        end
        prev,fp = e,f
    end
    out[end] < ETA_MAX && push!(out,ETA_MAX)
    return out
end

function _roots(c,P; cuts=nothing)
    bounds = cuts === nothing ? _cuts(c) : cuts
    roots = Float64[]
    target = P*c.volume/(c.units.pressure*c.T)
    f(e) = e*_z(c,e)-target
    for j in 1:length(bounds)-1
        lo,hi = bounds[j],bounds[j+1]
        _slope(c,(lo+hi)/2) > 0 || continue
        fl,fh = f(lo),f(hi)
        if fl <= 0 && fh >= 0
            # Use ideal scaling to tighten a very dilute first bracket.
            if lo == 0 && 0 < 2*target < hi && f(2*target) >= 0
                hi = 2*target
            end
            e = _bisect(f,lo,hi)
            r = e/c.volume
            residual = abs(_peta(c,e)-P)
            floorerr = 256*eps(Float64)*c.units.pressure*c.T*r*
                       max(1.0,abs(_slope(c,e)))
            if r > 0 && isfinite(r) && residual <= max(2e-9*P,floorerr)
                if isempty(roots) || abs(r-roots[end]) > 1e-10*r
                    push!(roots,r)
                end
            end
        end
    end
    return roots
end

function _density(c,P,phase; cuts=nothing)
    roots = _roots(c,P; cuts=cuts)
    isempty(roots) && throw(SolveError("no positive mechanically stable density root"))
    phase == :vapor && return first(roots)
    phase == :liquid && return last(roots)
    best = Inf
    selected = 0.0
    for r in roots
        z = _z(c,r*c.volume)
        z > 0 || continue
        g = _a(c,r)+z-1-log(z)
        if g < best
            best,selected = g,r
        end
    end
    selected > 0 || throw(SolveError("no finite Gibbs-energy minimum"))
    return selected
end

function _state(T,P,x,p,phase; frozen_k=nothing)
    c = _prepare(T,x,p; frozen_k=frozen_k)
    r = _density(c,P,phase)
    s = _full(c,r,p; frozen_k=frozen_k)
    return merge(s,(pressure_residual_Pa=s.P_Pa-P,))
end

function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    T = _positive(T_K,"T_K")
    P = _positive(P_Pa,"P_Pa")
    p = _parameters(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    xx = _composition(x,length(p.m))
    ph = _phase(phase)
    return _guard(() -> _state(T,P,xx,p,ph))
end