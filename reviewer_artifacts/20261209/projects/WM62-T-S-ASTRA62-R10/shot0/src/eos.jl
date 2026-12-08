# Gross and Sadowski (2001), Table 1. Each row corresponds to one
# power of packing fraction, starting with the constant term.
const ATABLE = [
     0.9105631445   -0.3084016918   -0.0906148351
     0.6361281449    0.1860531159    0.4527842806
     2.6861347891   -2.5030047259    0.5962700728
   -26.547362491    21.419793629    -1.7241829131
    97.759208784   -65.255885330    -4.1302112531
  -159.59154087     83.318680481    13.776631870
    91.297774084   -33.746922930    -8.6728470368
]

const BTABLE = [
     0.7240946941   -0.5755498075    0.0976883116
     2.2382791861    0.6995095521   -0.2557574982
    -4.0025849485    3.8925673390   -9.1558561530
   -21.003576815   -17.215471648    20.642075974
    26.855641363   192.67226447    -38.804430052
   206.55133841   -161.82646165     93.626774077
  -355.60235612   -165.20769346    -29.666905585
]

univ_cst(q::NamedTuple) =
    (converged=true, a=permutedims(ATABLE), b=permutedims(BTABLE))

function _positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vec(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name contains a nonfinite value"))
    return a
end

function _composition(v)
    x = _vec(v, "x")
    isempty(x) && throw(ArgumentError("composition cannot be empty"))
    all(t -> 0 <= t <= 1, x) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    s = sum(x)
    abs(s-1) <= 1.0e-10 || throw(ArgumentError("mole fractions must sum to one"))
    return x ./ s
end

function _matrix(kij, n)
    if kij isa AbstractMatrix
        size(kij) == (n,n) || throw(DimensionMismatch("kij must be n by n"))
        k = Matrix{Float64}(kij)
    elseif kij isa AbstractVector || kij isa Tuple
        length(kij) == n || throw(DimensionMismatch("kij must have n rows"))
        k = zeros(n,n)
        for i in 1:n
            row = _vec(kij[i], "kij row")
            length(row) == n || throw(DimensionMismatch("kij must have n columns"))
            k[i,:] .= row
        end
    else
        throw(ArgumentError("kij must be a symmetric matrix"))
    end
    all(isfinite, k) || throw(ArgumentError("nonfinite interaction parameter"))
    for i in 1:n
        abs(k[i,i]) <= 1.0e-13 ||
            throw(ArgumentError("kij diagonal must be zero"))
        k[i,i] = 0.0
        for j in 1:i-1
            abs(k[i,j]-k[j,i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (k[i,j]+k[j,i])/2
            k[i,j] = v
            k[j,i] = v
        end
    end
    return k
end

function _parameters(x,m,sigma,epsilon,kij,masses=nothing)
    xx = _composition(x)
    mm = _vec(m,"m")
    ss = _vec(sigma,"sigma_A")
    ee = _vec(epsilon,"epsilon_K")
    n = length(xx)
    length(mm) == length(ss) == length(ee) == n ||
        throw(DimensionMismatch("all component vectors must have equal length"))
    for v in (mm,ss,ee)
        all(t -> t > 0, v) ||
            throw(ArgumentError("segment numbers, diameters and energies must be positive"))
    end
    mass = if masses === nothing
        zeros(n)
    else
        M = _vec(masses,"molar_mass_g_mol")
        length(M) == n || throw(DimensionMismatch("wrong molar mass vector length"))
        all(t -> t > 0,M) || throw(ArgumentError("molar masses must be positive"))
        M ./ 1000
    end
    return (x=xx,m=mm,s=ss,e=ee,k=_matrix(kij,n),mass=mass)
end

function _phase(p; stable=true)
    s = lowercase(strip(string(p)))
    s in ("l","liquid") && return :liquid
    s in ("v","vapor","vapour") && return :vapor
    stable && s == "stable" && return :stable
    throw(ArgumentError("invalid phase selector $p"))
end

function _coefficients(table, m)
    f = (m-1)/m
    g = f*(m-2)/m
    return ntuple(i -> table[i,1]+f*table[i,2]+g*table[i,3], 7)
end

# Precompute the temperature and composition dependent terms. This
# function also accepts complex perturbations for analytic differentiation.
function _prepare(T,x,p,units=SI)
    n = length(x)
    d = [p.s[i]*(1-0.12*exp(-3*p.e[i]/T)) for i in 1:n]
    z = zero(T+x[1]+p.k[1,1])
    mbar = z
    s1 = z
    s2 = z
    s3 = z
    v1 = z
    v2 = z
    for i in 1:n
        w = x[i]*p.m[i]
        mbar += w
        s1 += w*d[i]
        s2 += w*d[i]^2
        s3 += w*d[i]^3
        for j in 1:n
            sigma = (p.s[i]+p.s[j])/2
            eij = sqrt(p.e[i]*p.e[j])*(1-p.k[i,j])/T
            weight = w*x[j]*p.m[j]*sigma^3
            v1 += weight*eij
            v2 += weight*eij^2
        end
    end
    # eta = vol * molar density. Number density is in molecules / A^3.
    vol = (pi/6)*units.NA*1.0e-30*s3
    a = _coefficients(ATABLE,mbar)
    b = _coefficients(BTABLE,mbar)
    return (T=T,x=x,m=p.m,d=d,mbar=mbar,s1=s1,s2=s2,s3=s3,
            vol=vol, D=s2^3/(mbar*s3^2), B=3*s1*s2/(mbar*s3),
            v1=v1,v2=v2,a=a,b=b,units=units)
end

@inline function _poly(a,t)
    s = a[7]
    for i in 6:-1:1
        s = s*t+a[i]
    end
    return s
end

@inline function _etapoly(a,t)
    s = 7*a[7]
    for i in 6:-1:1
        s = s*t+i*a[i]
    end
    return s
end

@inline function _c1(t,m)
    u = 1-t
    return inv(1+m*(8*t-2*t^2)/u^4+
               (1-m)*(20*t-27*t^2+12*t^3-2*t^4)/(u*(2-t))^2)
end

@inline function _c2(t,m,c1)
    u = 1-t
    return -c1^2*(m*(-4*t^2+20*t+8)/u^5+
                  (1-m)*(2*t^3+12*t^2-48*t+40)/(u*(2-t))^3)
end

_logplus(x::Real) = log1p(x)
_logplus(x::Complex) = log(1+x)

# Reduced residual Helmholtz energy at fixed molar density.
# The rearrangement of A.6 avoids divisions by small density moments.
function _alpha(c,r)
    t = c.vol*r
    u = 1-t
    lnu = _logplus(-t)
    ahs = c.B*t/u + c.D*t/u^2 + (c.D-1)*lnu
    ahc = c.mbar*ahs
    z2 = t*c.s2/c.s3
    for i in eachindex(c.x)
        w = c.d[i]*z2/(2*u)
        lng = _logplus(w)+_logplus(2*w)-lnu
        ahc -= c.x[i]*(c.m[i]-1)*lng
    end
    nr = r*c.units.NA*1.0e-30
    adisp = -pi*nr*(2*_poly(c.a,t)*c.v1+
                    c.mbar*_c1(t,c.mbar)*_poly(c.b,t)*c.v2)
    return ahc+adisp
end

# Analytical density derivative, equations A.24 through A.31.
# gii = (1+w)(1+2w)/(1-eta), w = d_i*zeta2/(2*(1-eta)).
@inline function _Z(c,t)
    u = 1-t
    zhs = t/u+c.B*t/u^2+c.D*(3-t)*t^2/u^3
    zhc = c.mbar*zhs
    z2 = t*c.s2/c.s3
    for i in eachindex(c.x)
        w = c.d[i]*z2/(2*u)
        dlogg = t/u + (w/u)*(inv(1+w)+2/(1+2*w))
        zhc -= c.x[i]*(c.m[i]-1)*dlogg
    end
    C1 = _c1(t,c.mbar)
    C2 = _c2(t,c.mbar,C1)
    nrpi = 6*t/c.s3
    zd = -nrpi*(2*_etapoly(c.a,t)*c.v1+
                c.mbar*(C1*_etapoly(c.b,t)+C2*t*_poly(c.b,t))*c.v2)
    return 1+zhc+zd
end

@inline _pressure(c,r) = r*c.units.Rp*c.T*_Z(c,c.vol*r)
@inline _peta(c,t) = (c.units.Rp*c.T/c.vol)*t*_Z(c,t)

function _check_eta(t)
    isfinite(t) && 0 < t <= ETA_MAX ||
        throw(DomainError(t,"packing fraction must be positive and at most pi/(3sqrt(2))"))
end

# Complex-step derivatives have no subtraction of nearly equal real values.
# x_k is varied independently at fixed T and molecular number density.
function _chemical(c,p,r,Z)
    a = _alpha(c,r)
    if length(c.x) == 1
        return [a+Z-1], a
    end
    h = 1.0e-24
    grad = zeros(length(c.x))
    xx = ComplexF64.(c.x)
    for i in eachindex(xx)
        xx[i] = complex(c.x[i],h)
        grad[i] = imag(_alpha(_prepare(c.T,xx,p,c.units),r))/h
        xx[i] = complex(c.x[i],0.0)
    end
    common = a+(Z-1)-sum(c.x .* grad)
    return grad .+ common, a
end

function _caloric(c,p,r,Z; dkdt=nothing)
    h = 1.0e-20*c.T
    pc = dkdt === nothing ? p : merge(p,(k=p.k .+ (im*h).*dkdt,))
    cc = _prepare(complex(c.T,h),c.x,pc,c.units)
    a = _alpha(c,r)
    at = imag(_alpha(cc,r))/h
    A = c.units.Ra*c.T*a
    H = c.units.Ra*c.T*(-c.T*at+Z-1)
    Sv = c.units.Ra*(-a-c.T*at)
    Sp = Z > 0 ? Sv+c.units.Ra*log(Z) : NaN
    return (Ares_J_mol=A,Hres_J_mol=H,Sres_J_mol_K=Sv,
            Sres_TV_J_mol_K=Sv,Sres_TP_J_mol_K=Sp,
            Hres_RT=-c.T*at+Z-1)
end

function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    T = _positive(T_K,"T_K")
    r = _positive(rho_mol_m3,"rho_mol_m3")
    p = _parameters(x,m,sigma_A,epsilon_K,kij)
    c = _prepare(T,p.x,p)
    t = c.vol*r
    _check_eta(t)
    Z = _Z(c,t)
    P = Z*r*R*T
    A = R*T*_alpha(c,r)
    all(isfinite,(Z,P,A)) || throw(DomainError(t,"nonfinite EOS evaluation"))
    return (converged=true,P_Pa=P,Z=Z,Ares_J_mol=A,rho_mol_m3=r,eta=t)
end