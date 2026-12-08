# First-order forward differentiation, implemented locally using Base only.
# Composition derivatives are unconstrained derivatives at fixed number density.
#
# This internal scalar deliberately does not inherit Number: all operations
# used by the kernel have explicit methods, without Base numeric-promotion
# fallbacks or overlapping Number power methods.
struct Jet
    v::Float64
    d::Vector{Float64}
end
value(x::Real) = x
value(x::Jet) = x.v

function seed(v, i, n)
    d = zeros(n)
    d[i] = 1.0
    Jet(Float64(v), d)
end
Base.:+(a::Jet, b::Jet) = Jet(a.v+b.v, a.d+b.d)
Base.:+(a::Jet, b::Real) = Jet(a.v+b, copy(a.d))
Base.:+(a::Real, b::Jet) = b+a
Base.:-(a::Jet) = Jet(-a.v, -a.d)
Base.:-(a::Jet, b::Jet) = Jet(a.v-b.v, a.d-b.d)
Base.:-(a::Jet, b::Real) = Jet(a.v-b, copy(a.d))
Base.:-(a::Real, b::Jet) = Jet(a-b.v, -b.d)
Base.:*(a::Jet, b::Jet) = Jet(a.v*b.v, a.d*b.v+b.d*a.v)
Base.:*(a::Jet, b::Real) = Jet(a.v*b, a.d*b)
Base.:*(a::Real, b::Jet) = b*a
Base.:/(a::Jet, b::Jet) = Jet(a.v/b.v, (a.d*b.v-b.d*a.v)/(b.v*b.v))
Base.:/(a::Jet, b::Real) = Jet(a.v/b, a.d/b)
Base.:/(a::Real, b::Jet) = Jet(a/b.v, (-a/(b.v*b.v))*b.d)
function Base.:^(a::Jet, p::Integer)
    p == 0 && return Jet(1.0, zeros(length(a.d)))
    Jet(a.v^p, (p*a.v^(p-1))*a.d)
end
# Julia lowers literal exponents separately from runtime exponents.
# Route both through the same derivative rule.
Base.literal_pow(::typeof(^), a::Jet, ::Val{p}) where {p} = a^p
Base.zero(a::Jet) = Jet(0.0, zeros(length(a.d)))
Base.one(a::Jet) = Jet(1.0, zeros(length(a.d)))
Base.inv(a::Jet) = 1/a
Base.exp(a::Jet) = Jet(exp(a.v), exp(a.v)*a.d)
Base.log(a::Jet) = Jet(log(a.v), a.d/a.v)
Base.log1p(a::Jet) = Jet(log1p(a.v), a.d/(1+a.v))
Base.sqrt(a::Jet) = Jet(sqrt(a.v), a.d/(2sqrt(a.v)))

# Rows correspond to polynomial powers 0:6, columns to coefficient families 0:2.
const ACOEF = [
  0.9105631445 -0.3084016918 -0.0906148351;
  0.6361281449  0.1860531159  0.4527842806;
  2.6861347891 -2.5030047259  0.5962700728;
 -26.547362491 21.419793629 -1.7241829131;
  97.759208784 -65.255885330 -4.1302112531;
 -159.59154087 83.318680481 13.776631870;
  91.297774084 -33.746922930 -8.6728470368
]
const BCOEF = [
  0.7240946941 -0.5755498075  0.0976883116;
  2.2382791861  0.6995095521 -0.2557574982;
 -4.0025849485  3.8925673390 -9.1558561530;
 -21.003576815 -17.215471648 20.642075974;
  26.855641363 192.67226447 -38.804430052;
  206.55133841 -161.82646165 93.626774077;
 -355.60235612 -165.20769346 -29.666905585
]

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}       # kg/mol
    ka::Matrix{Float64}
    kb::Matrix{Float64}         # kij = ka + kb * 1e-4 * T
end

function positive(a, label)
    isfinite(a) && a > 0 || throw(ArgumentError("$label must be finite and positive"))
    Float64(a)
end

function composition(x, n)
    length(x) == n || throw(ArgumentError("composition length does not match parameters"))
    xx = Float64.(collect(x))
    all(isfinite, xx) && all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(xx)-1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one; no automatic normalization"))
    xx
end

function _model(m, sigma, epsilon, masses_g, kij; kb=zeros(length(m), length(m)))
    n = length(m)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(sigma) == length(epsilon) == length(masses_g) == n ||
        throw(ArgumentError("parameter vectors must have equal lengths"))
    size(kij) == (n,n) && size(kb) == (n,n) ||
        throw(ArgumentError("interaction matrices must be n by n"))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    ww = Float64.(collect(masses_g))
    for (v, label) in ((mm,"m"), (ss,"sigma_A"), (ee,"epsilon_K"), (ww,"molar mass"))
        all(t -> isfinite(t) && t > 0, v) ||
            throw(ArgumentError("$label entries must be finite and positive"))
    end
    kk = Matrix{Float64}(kij)
    bb = Matrix{Float64}(kb)
    for (v, label) in ((kk,"kij"), (bb,"kij slope"))
        all(isfinite, v) || throw(ArgumentError("$label must be finite"))
        maximum(abs.(v-transpose(v))) <= 1e-12 ||
            throw(ArgumentError("$label must be symmetric"))
        maximum(abs.([v[i,i] for i in 1:n])) <= 1e-12 ||
            throw(ArgumentError("$label diagonal must be zero"))
    end
    Model(mm, ss, ee, ww/1000, kk, bb)
end

function phasecheck(phase; stable=true)
    allowed = stable ? ("liquid","vapor","stable") : ("liquid","vapor")
    phase in allowed || throw(ArgumentError("phase must be one of $(allowed)"))
    String(phase)
end

diameters(T, model) =
    [model.sigma[i]*(1-0.12*exp(-3*model.epsilon[i]/T)) for i in eachindex(model.m)]

function eta_scale(T, x, model)
    d = diameters(T, model)
    s3 = sum(x[i]*model.m[i]*d[i]^3 for i in eachindex(x))
    # Molar density per unit packing fraction.
    6/(pi*s3*Navo*1e-30)
end

# Gross & Sadowski A.4--A.31, with the corrections already present in Titan:
# reciprocal C1; squared contact denominator; direct chain composition term
# is generated by differentiating the full Helmholtz expression.
function kernel(T, rho_mol_m3, x, model)
    rn = rho_mol_m3*Navo*1e-30
    n = length(x)
    d = diameters(T, model)
    z = [T*0+x[1]*0 for _ in 1:4]
    mb = T*0+x[1]*0
    for i in 1:n
        mb = mb+x[i]*model.m[i]
        for k in 0:3
            z[k+1] = z[k+1]+(pi/6)*rn*x[i]*model.m[i]*d[i]^k
        end
    end
    z0,z1,z2,eta = z
    ev = value(eta)
    0 < ev < ETAMAX ||
        throw(DomainError(ev, "packing fraction must lie strictly between zero and closest packing"))
    w = 1-eta
    g = [1/w+(d[i]/2)*3*z2/w^2+(d[i]/2)^2*2*z2^2/w^3 for i in 1:n]
    rg = [eta/w^2+(d[i]/2)*(3*z2/w^2+6*z2*eta/w^3)+
          (d[i]/2)^2*(4*z2^2/w^3+6*z2^2*eta/w^4) for i in 1:n]
    Zhs = eta/w+3*z1*z2/(z0*w^2)+(3-eta)*z2^3/(z0*w^3)
    ahs = (3*z1*z2/w+z2^3/(eta*w^2)+
           (z2^3/eta^2-z0)*log1p(-eta))/z0
    ahc = mb*ahs
    Zhc = mb*Zhs
    for i in 1:n
        ahc = ahc-x[i]*(model.m[i]-1)*log(g[i])
        Zhc = Zhc-x[i]*(model.m[i]-1)*rg[i]/g[i]
    end
    F = (8*eta-2*eta^2)/w^4
    G = (20*eta-27*eta^2+12*eta^3-2*eta^4)/(w^2*(2-eta)^2)
    C1 = 1/(1+mb*F+(1-mb)*G)
    C2 = -C1^2*(mb*(-4*eta^2+20*eta+8)/w^5+
               (1-mb)*(2*eta^3+12*eta^2-48*eta+40)/(w^3*(2-eta)^3))
    I1 = T*0+x[1]*0
    I2 = T*0+x[1]*0
    DI1 = T*0+x[1]*0
    DI2 = T*0+x[1]*0
    for k in 0:6
        ai = ACOEF[k+1,1]+(mb-1)/mb*ACOEF[k+1,2]+
             (mb-1)*(mb-2)/mb^2*ACOEF[k+1,3]
        bi = BCOEF[k+1,1]+(mb-1)/mb*BCOEF[k+1,2]+
             (mb-1)*(mb-2)/mb^2*BCOEF[k+1,3]
        I1 = I1+ai*eta^k
        I2 = I2+bi*eta^k
        DI1 = DI1+(k+1)*ai*eta^k
        DI2 = DI2+(k+1)*bi*eta^k
    end
    S1 = T*0+x[1]*0
    S2 = T*0+x[1]*0
    for i in 1:n, j in 1:n
        sij = (model.sigma[i]+model.sigma[j])/2
        eij = sqrt(model.epsilon[i]*model.epsilon[j])*
              (1-model.ka[i,j]-model.kb[i,j]*1e-4*T)
        wt = x[i]*x[j]*model.m[i]*model.m[j]*sij^3
        S1 = S1+wt*eij/T
        S2 = S2+wt*(eij/T)^2
    end
    adisp = -2*pi*rn*I1*S1-pi*rn*mb*C1*I2*S2
    Zdisp = -2*pi*rn*DI1*S1-pi*rn*mb*(C1*DI2+C2*eta*I2)*S2
    (a=ahc+adisp, Z=1+Zhc+Zdisp, eta=eta, ahc=ahc, adisp=adisp)
end

function pressure_raw(T, rho, x, model)
    k = kernel(T, rho, x, model)
    (P_Pa=k.Z*R*T*rho, Z=k.Z, Ares_J_mol=R*T*k.a,
     eta=k.eta, converged=true)
end

function properties(T, rho, x, model)
    n = length(x)
    tj = seed(T, 1, n+1)
    xj = [seed(x[i], i+1, n+1) for i in 1:n]
    k = kernel(tj, rho, xj, model)
    a = k.a.v
    Z = k.Z.v
    dx = k.a.d[2:end]
    mu = (a+Z-1) .+ dx .- sum(x.*dx)
    lnphi = Z > 0 ? mu .- log(Z) : fill(NaN,n)
    h = -T*k.a.d[1]+Z-1
    s = Z > 0 ? -a-T*k.a.d[1]+log(Z) : NaN
    M = sum(x.*model.mass)
    ok = Z > 0 && all(isfinite, lnphi) && isfinite(h) && isfinite(s)
    (rho_mol_m3=rho, rho_kg_m3=rho*M,
     molar_density_mol_m3=rho, mass_density_kg_m3=rho*M, Z=Z,
     Ares_J_mol=R*T*a, Hres_J_mol=R*T*h, Sres_J_mol_K=R*s,
     lnphi=lnphi, phi=exp.(lnphi), muskT_k=mu,
     eta=k.eta.v, P_Pa=Z*R*T*rho, hressRT=h,
     converged=ok, message=ok ? "ok" : "nonpositive Z or nonfinite property")
end

function failed_state(n, message)
    (rho_mol_m3=NaN, rho_kg_m3=NaN,
     molar_density_mol_m3=NaN, mass_density_kg_m3=NaN,
     Z=NaN, Ares_J_mol=NaN,
     Hres_J_mol=NaN, Sres_J_mol_K=NaN, lnphi=fill(NaN,n),
     phi=fill(NaN,n), muskT_k=fill(NaN,n), eta=NaN, P_Pa=NaN,
     hressRT=NaN, converged=false, message=message)
end

struct Isotherm
    T::Float64
    x::Vector{Float64}
    model::Model
    scale::Float64
    eta::Vector{Float64}
    P::Vector{Float64}
end

function isotherm(T, x, model)
    scale = eta_scale(T, x, model)
    grid = vcat([0.0], 10.0 .^ collect(range(-13,log10(0.03),length=130)),
                collect(range(0.03,ETAMAX-1e-8,length=750))[2:end])
    pp = zeros(length(grid))
    for i in 2:length(grid)
        pp[i] = pressure_raw(T,grid[i]*scale,x,model).P_Pa
    end
    Isotherm(T,copy(x),model,scale,grid,pp)
end

function bisect_root(f, lo, hi, flo, fhi; atol=1e-7, rtol=2e-11, target=1.0)
    signbit(flo) != signbit(fhi) || return (NaN,false,0)
    for it in 1:100
        mid = (lo+hi)/2
        fm = f(mid)
        isfinite(fm) || return (NaN,false,it)
        if abs(fm) <= atol+rtol*abs(target) ||
           hi-lo <= 2e-14*max(abs(mid),1e-12)
            return (mid,true,it)
        end
        if signbit(fm) == signbit(flo)
            lo,flo = mid,fm
        else
            hi,fhi = mid,fm
        end
    end
    ((lo+hi)/2,false,100)
end

function stable_slope(iso, eta)
    h = min(max(eta*1e-5,1e-10), eta/2, (ETAMAX-eta)/2)
    h > 0 || return false
    p1 = pressure_raw(iso.T,(eta-h)*iso.scale,iso.x,iso.model).P_Pa
    p2 = pressure_raw(iso.T,(eta+h)*iso.scale,iso.x,iso.model).P_Pa
    p2 > p1
end

function density_roots(iso::Isotherm, P)
    found = Float64[]
    for i in 1:length(iso.eta)-1
        lo,hi = iso.eta[i],iso.eta[i+1]
        fl,fh = iso.P[i]-P,iso.P[i+1]-P
        if fl == 0 && lo > 0
            stable_slope(iso,lo) && push!(found,lo*iso.scale)
        elseif signbit(fl) != signbit(fh)
            f(e) = pressure_raw(iso.T,e*iso.scale,iso.x,iso.model).P_Pa-P
            root,ok,_ = bisect_root(f,lo,hi,fl,fh; target=P)
            ok && stable_slope(iso,root) && push!(found,root*iso.scale)
        end
    end
    if iso.P[end] == P && stable_slope(iso,iso.eta[end])
        push!(found,iso.eta[end]*iso.scale)
    end
    sort!(found)
    result = Float64[]
    for r in found
        (isempty(result) || abs(r-result[end]) > 1e-7*max(r,1.0)) && push!(result,r)
    end
    result
end

function select_state(T, P, x, model, phase; iso=nothing)
    tab = iso === nothing ? isotherm(T,x,model) : iso
    roots = density_roots(tab,P)
    isempty(roots) && return failed_state(length(x),"no mechanically stable density root found")
    if phase == "vapor"
        r = first(roots)
    elseif phase == "liquid"
        r = last(roots)
    else
        gg = Float64[]
        for rr in roots
            k = kernel(T,rr,x,model)
            push!(gg,k.a+k.Z-1-log(k.Z))
        end
        r = roots[argmin(gg)]
    end
    result = properties(T,r,x,model)
    merge(result,(root_count=length(roots), density_roots_mol_m3=roots,
                  pressure_relative_residual=(result.P_Pa-P)/P))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K,"T_K")
    rho = positive(rho_mol_m3,"rho_mol_m3")
    model = _model(m,sigma_A,epsilon_K,ones(length(m)),kij)
    xx = composition(x,length(m))
    pressure_raw(T,rho,xx,model)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive(T_K,"T_K")
    P = positive(P_Pa,"P_Pa")
    ph = phasecheck(phase)
    model = _model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    xx = composition(x,length(m))
    select_state(T,P,xx,model,ph)
end

function frozen_model(model,T)
    Model(copy(model.m),copy(model.sigma),copy(model.epsilon),copy(model.mass),
          model.ka+model.kb*(1e-4*T),zeros(size(model.kb)))
end

function safe_pressure(T,rho,x,model)
    try
        pressure_raw(T,rho,x,model).P_Pa
    catch e
        e isa DomainError || rethrow()
        NaN
    end
end

function inverse_temperature(P,rho,x,model; guess=273.0)
    T = positive(guess,"T_guess_K")
    for it in 1:80
        p = safe_pressure(T,rho,x,model)
        if !isfinite(p)
            break
        end
        abs(p-P) <= 1e-8*P && return (T,true,it)
        h = 1e-5*T
        d = (safe_pressure(T+h,rho,x,model)-safe_pressure(T-h,rho,x,model))/(2h)
        isfinite(d) && d != 0 || break
        step = clamp((p-P)/d,-T/2,T)
        tn = T-step
        tn > 0 && isfinite(tn) || break
        T = tn
    end
    # A bounded fallback; nearest bracket to the documented initial temperature.
    grid = 10.0 .^ collect(range(-1,5,length=240))
    brackets = Tuple{Float64,Float64,Float64,Float64}[]
    prev = safe_pressure(grid[1],rho,x,model)-P
    for i in 2:length(grid)
        f = safe_pressure(grid[i],rho,x,model)-P
        if isfinite(prev) && isfinite(f) && signbit(prev) != signbit(f)
            push!(brackets,(grid[i-1],grid[i],prev,f))
        end
        if isfinite(f) && abs(f) <= 1e-8*P
            return (grid[i],true,80+i)
        end
        prev = f
    end
    isempty(brackets) && return (NaN,false,320)
    distances = [abs(log(sqrt(b[1]*b[2])/guess)) for b in brackets]
    lo,hi,fl,fh = brackets[argmin(distances)]
    f(t) = safe_pressure(t,rho,x,model)-P
    root,ok,it = bisect_root(f,lo,hi,fl,fh; target=P)
    (root,ok,320+it)
end

# Source finite-difference caloric method, retaining its arithmetic mean molecular
# mass in the native Cp/ssound outputs. Corrected mixture outputs are also provided.
function heat_capacity_raw(T,P,x,model,phase,cp0; source_mass=false)
    state = select_state(T,P,x,model,phase)
    if !state.converged
        return (converged=false, rho=NaN, Cp=NaN, Cv=NaN, ssound=NaN,
                Cp_corrected=NaN, ssound_corrected=NaN, message=state.message)
    end
    rho = state.rho_mol_m3
    delta = 1e-3
    hT = delta*T
    hr = delta*rho
    c = pressure_raw(T,rho,x,model)
    t1 = pressure_raw(T-hT,rho,x,model)
    t2 = pressure_raw(T+hT,rho,x,model)
    r1 = pressure_raw(T,rho-hr,x,model)
    r2 = pressure_raw(T,rho+hr,x,model)
    att = (t2.Ares_J_mol-2*c.Ares_J_mol+t1.Ares_J_mol)/hT^2
    pr = (r2.P_Pa-r1.P_Pa)/(2hr)
    pt = (t2.P_Pa-t1.P_Pa)/(2hT)
    kt = 1/(rho*pr)
    alpha = kt*pt
    Cv = cp0-R-T*att
    M = sum(x.*model.mass)
    Ma = sum(model.mass)/length(model.mass)
    Cpc = Cv+T*alpha^2/kt/rho
    Cp = source_mass ? Cv+T*alpha^2/kt/rho*(Ma/M) : Cpc
    massrho = rho*M
    s2 = Cp/Cv/kt/massrho
    sc2 = Cpc/Cv/kt/massrho
    ok = isfinite(Cp) && isfinite(Cv) && kt > 0 && Cv > 0 && Cp > 0 && s2 > 0
    (rho=massrho, Cp=Cp, Cv=Cv, ssound=s2 > 0 ? sqrt(s2) : NaN,
     Cp_corrected=Cpc, ssound_corrected=sc2 > 0 ? sqrt(sc2) : NaN,
     k_T=kt, alpha=alpha, converged=ok,
     message=ok ? "ok" : "unstable mechanical or caloric state")
end

function heat_capacity(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,
                       phase,Cp0_J_mol_K)
    T = positive(T_K,"T_K")
    P = positive(P_Pa,"P_Pa")
    model = _model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    xx = composition(x,length(m))
    ph = phasecheck(phase)
    cp0 = if Cp0_J_mol_K isa Number
        Float64(Cp0_J_mol_K)
    else
        length(Cp0_J_mol_K) == length(xx) ||
            throw(ArgumentError("ideal heat-capacity vector has wrong length"))
        sum(xx.*Float64.(Cp0_J_mol_K))
    end
    isfinite(cp0) || throw(ArgumentError("ideal heat capacity must be finite"))
    heat_capacity_raw(T,P,xx,model,ph,cp0)
end

univ_cst(q::NamedTuple) =
    (a=copy(permutedims(ACOEF)), b=copy(permutedims(BCOEF)), converged=true)