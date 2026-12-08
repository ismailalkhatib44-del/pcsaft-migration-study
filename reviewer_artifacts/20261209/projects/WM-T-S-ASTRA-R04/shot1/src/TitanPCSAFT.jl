module TitanPCSAFT

using Printf

export evaluate_state, evaluate_pressure, bubble_point
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV, cpcv_ssound
export cp_solid, cp0_idealgas_joback, read_database_pcsaft, extract_species_prop
export univ_cst, intext_linear, resol_sys2x2, binary_N2CH4_demo
export legacy_enthalpy, paper_alkane_parameters, reference_parameters, utilities

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const ANGSTROM = 1e-10
const NUMBER_FACTOR = NA * ANGSTROM^3
const ETA_MAX = pi / (3sqrt(2.0))
const DATA = joinpath(@__DIR__, "..", "data")

# Rows correspond to polynomial degrees 0:6; columns to chain terms 0:2.
const AC = [
 0.9105631445 -0.3084016918 -0.0906148351
 0.6361281449 0.1860531159 0.4527842806
 2.6861347891 -2.5030047259 0.5962700728
 -26.547362491 21.419793629 -1.7241829131
 97.759208784 -65.255885330 -4.1302112531
 -159.59154087 83.318680481 13.776631870
 91.297774084 -33.746922930 -8.6728470368
]
const BC = [
 0.7240946941 -0.5755498075 0.0976883116
 2.2382791861 0.6995095521 -0.2557574982
 -4.0025849485 3.8925673390 -9.1558561530
 -21.003576815 -17.215471648 20.642075974
 26.855641363 192.67226447 -38.804430052
 206.55133841 -161.82646165 93.626774077
 -355.60235612 -165.20769346 -29.666905585
]

# A small first-order directional derivative type, implemented locally.
# It differentiates the Helmholtz function at fixed molecular number density.
struct D <: Number
    v::Float64
    d::Float64
end
value(x::Real) = x
value(x::D) = x.v
Base.zero(::Type{D}) = D(0.0, 0.0)
Base.zero(::D) = zero(D)
Base.one(::Type{D}) = D(1.0, 0.0)
Base.one(::D) = one(D)
Base.:+(a::D,b::D) = D(a.v+b.v,a.d+b.d)
Base.:+(a::D,b::Real) = D(a.v+b,a.d)
Base.:+(a::Real,b::D) = b+a
Base.:-(a::D) = D(-a.v,-a.d)
Base.:-(a::D,b::D) = D(a.v-b.v,a.d-b.d)
Base.:-(a::D,b::Real) = D(a.v-b,a.d)
Base.:-(a::Real,b::D) = D(a-b.v,-b.d)
Base.:*(a::D,b::D) = D(a.v*b.v,a.d*b.v+a.v*b.d)
Base.:*(a::D,b::Real) = D(a.v*b,a.d*b)
Base.:*(a::Real,b::D) = b*a
Base.:/(a::D,b::D) = D(a.v/b.v,(a.d-a.v/b.v*b.d)/b.v)
Base.:/(a::D,b::Real) = D(a.v/b,a.d/b)
Base.:/(a::Real,b::D) = D(a/b.v,-a*b.d/b.v^2)
Base.:^(a::D,p::Integer) = p == 0 ? one(D) : D(a.v^p,p*a.v^(p-1)*a.d)
Base.exp(a::D) = D(exp(a.v),exp(a.v)*a.d)
Base.log(a::D) = D(log(a.v),a.d/a.v)
Base.log1p(a::D) = D(log1p(a.v),a.d/(1+a.v))

positive(v, name) = (isfinite(v) && v > 0) ? Float64(v) :
    throw(ArgumentError("$name must be finite and positive"))

function composition(x, n)
    length(x) == n && n > 0 || throw(ArgumentError("invalid composition dimensions"))
    y = Float64.(collect(x))
    all(isfinite,y) && all(y .>= 0) || throw(ArgumentError("invalid mole fractions"))
    abs(sum(y)-1) <= 1e-10 || throw(ArgumentError("mole fractions must sum to one"))
    y ./ sum(y)
end

function parameters(x,m,s,e,k,M=nothing)
    n = length(m)
    y = composition(x,n)
    length(s) == n && length(e) == n || throw(ArgumentError("parameter dimensions differ"))
    mm,ss,ee = Float64.(collect(m)),Float64.(collect(s)),Float64.(collect(e))
    for (v,name) in ((mm,"m"),(ss,"sigma_A"),(ee,"epsilon_K"))
        all(isfinite,v) && all(v .> 0) || throw(ArgumentError("$name must be positive"))
    end
    size(k) == (n,n) || throw(ArgumentError("kij must be n by n"))
    kk = Matrix{Float64}(k)
    all(isfinite,kk) || throw(ArgumentError("nonfinite kij"))
    maximum(abs.(kk-transpose(kk))) <= 1e-12 || throw(ArgumentError("asymmetric kij"))
    maximum(abs.([kk[i,i] for i in 1:n])) <= 1e-12 ||
        throw(ArgumentError("kij diagonal must be zero"))
    kk = (kk+transpose(kk))/2
    for i in 1:n
        kk[i,i] = 0
    end
    masses = M === nothing ? ones(n) : Float64.(collect(M))
    length(masses) == n && all(isfinite,masses) && all(masses .> 0) ||
        throw(ArgumentError("invalid molar masses"))
    (x=y,m=mm,s=ss,e=ee,k=kk,M=masses)
end

diameters(T,s,e) = [s[i]*(1-0.12exp(-3e[i]/T)) for i in eachindex(s)]

# Gross & Sadowski A.3-A.31; source corrections to A.7 and A.35 retained.
# x is deliberately unconstrained INSIDE this function for A.33 derivatives.
function core(T,n,x,m,s,e,k)
    d = diameters(T,s,e)
    c = [sum(x[i]*m[i]*d[i]^j for i in eachindex(x)) for j in 0:3]
    mb = c[1]
    f = pi*n/6
    z0,z1,z2,eta = [f*c[j] for j in 1:4]
    0 <= value(eta) < 1 || throw(DomainError(value(eta),"packing fraction outside [0,1)"))
    u = 1-eta
    # Algebraically equivalent to A.6, without division by number density.
    r = c[3]^3/(c[1]*c[4]^2)
    ahs = 3f*c[2]*c[3]/(c[1]*u) + eta*r/u^2 + (r-1)*log1p(-eta)
    zhs = eta/u + 3f*c[2]*c[3]/(c[1]*u^2) +
          (3-eta)*f^2*c[3]^3/(c[1]*u^3)
    ahc = mb*ahs
    zhc = mb*zhs
    for i in eachindex(x)
        h = d[i]/2
        g = 1/u + h*3z2/u^2 + h^2*2z2^2/u^3
        rg = eta/u^2 + h*(3z2/u^2+6z2*eta/u^3) +
             h^2*(4z2^2/u^3+6z2^2*eta/u^4)
        ahc -= x[i]*(m[i]-1)*log(g)
        zhc -= x[i]*(m[i]-1)*rg/g
    end
    c1 = 1/(1+mb*(8eta-2eta^2)/u^4 +
        (1-mb)*(20eta-27eta^2+12eta^3-2eta^4)/(u^2*(2-eta)^2))
    c2 = -c1^2*(mb*(-4eta^2+20eta+8)/u^5 +
        (1-mb)*(2eta^3+12eta^2-48eta+40)/(u^3*(2-eta)^3))
    i1,i2,j1,j2 = 0.0,0.0,0.0,0.0
    for j in 0:6
        a = AC[j+1,1]+(mb-1)/mb*AC[j+1,2]+(mb-1)*(mb-2)/mb^2*AC[j+1,3]
        b = BC[j+1,1]+(mb-1)/mb*BC[j+1,2]+(mb-1)*(mb-2)/mb^2*BC[j+1,3]
        i1 += a*eta^j
        i2 += b*eta^j
        j1 += (j+1)*a*eta^j
        j2 += (j+1)*b*eta^j
    end
    s1,s2 = 0.0,0.0
    for i in eachindex(x), j in eachindex(x)
        sig = (s[i]+s[j])/2
        ek = sqrt(e[i]*e[j])*(1-k[i,j])/T
        w = x[i]*x[j]*m[i]*m[j]*sig^3
        s1 += w*ek
        s2 += w*ek^2
    end
    adisp = -2pi*n*i1*s1-pi*n*mb*c1*i2*s2
    zdisp = -2pi*n*j1*s1-pi*n*mb*(c1*j2+c2*eta*i2)*s2
    (a=ahc+adisp,Z=1+zhc+zdisp,eta=eta,a_hc=ahc,a_disp=adisp)
end

function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    T = positive(T_K,"T_K")
    rho = positive(rho_mol_m3,"rho_mol_m3")
    p = parameters(x,m,sigma_A,epsilon_K,kij)
    z = core(T,rho*NUMBER_FACTOR,p.x,p.m,p.s,p.e,p.k)
    z.eta < ETA_MAX || throw(DomainError(z.eta,"exceeds close packing"))
    P = rho*R*T*z.Z
    (P_Pa=P,Z=z.Z,Ares_J_mol=R*T*z.a,
     converged=isfinite(P) && isfinite(z.a),eta=z.eta)
end

function properties(T,rho,p; dk=zeros(length(p.x),length(p.x)))
    n = rho*NUMBER_FACTOR
    z = core(T,n,p.x,p.m,p.s,p.e,p.k)
    grad = zeros(length(p.x))
    for i in eachindex(p.x)
        xx = [D(p.x[j],i == j ? 1.0 : 0.0) for j in eachindex(p.x)]
        grad[i] = core(T,n,xx,p.m,p.s,p.e,p.k).a.d
    end
    kt = [D(p.k[i,j],dk[i,j]) for i in eachindex(p.x),j in eachindex(p.x)]
    at = core(D(T,1.0),n,p.x,p.m,p.s,p.e,kt).a.d
    mu = z.a+z.Z-1 .+ grad .- sum(p.x.*grad)
    valid = z.Z > 0 && isfinite(z.Z) && isfinite(z.a) && isfinite(at) && all(isfinite,mu)
    lnphi = valid ? mu .- log(z.Z) : fill(NaN,length(mu))
    H = R*T*(-T*at+z.Z-1)
    # Public Sres uses the ideal gas at the same T and molar density:
    # Sres(T,rho) = -(partial Ares/partial T)_(rho,x).
    # Preserve the same-T,P convention separately (Gross A.47-A.48).
    S = valid ? R*(-T*at-z.a) : NaN
    S_TP = valid ? S+R*log(z.Z) : NaN
    (rho_mol_m3=rho,rho_kg_m3=rho*sum(p.x.*p.M)/1000,
     P_Pa=rho*R*T*z.Z,T_K=T,Z=z.Z,Ares_J_mol=R*T*z.a,
     Hres_J_mol=H,Sres_J_mol_K=S,Sres_TP_J_mol_K=S_TP,
     lnphi=lnphi,muskT_k=mu,
     eta=z.eta,converged=valid,status=valid ? "ok" : "nonpositive_Z_or_nonfinite",
     a_reduced=z.a,da_dT=at)
end

function failed_state(T,n,status)
    (rho_mol_m3=NaN,rho_kg_m3=NaN,P_Pa=NaN,T_K=T,Z=NaN,
     Ares_J_mol=NaN,Hres_J_mol=NaN,Sres_J_mol_K=NaN,Sres_TP_J_mol_K=NaN,
     lnphi=fill(NaN,n),muskT_k=fill(NaN,n),eta=NaN,
     converged=false,status=status,a_reduced=NaN,da_dT=NaN)
end

# Locate monotonic pressure branches by finding spinodals.
# This avoids assigning an unstable middle root to a requested phase.
function branches(T,p)
    d = diameters(T,p.s,p.e)
    ns = 6/(pi*sum(p.x.*p.m.*d.^3))
    pref = ns*R*T/NUMBER_FACTOR
    pressure(eta) = pref*eta*core(T,ns*eta,p.x,p.m,p.s,p.e,p.k).Z
    slope(eta) = pressure(D(Float64(eta),1.0)).d
    top = ETA_MAX*(1-1e-10)
    grid = vcat(0.0,exp.(range(log(1e-12),log(0.01),length=65)),
                collect(range(0.011,top,length=512)))
    extrema = Float64[]
    a = grid[1]
    da = slope(a)
    for b in grid[2:end]
        db = slope(b)
        if isfinite(da) && isfinite(db) && signbit(da) != signbit(db)
            lo,hi,dlo = a,b,da
            for it in 1:65
                mid = (lo+hi)/2
                dm = slope(mid)
                if signbit(dm) == signbit(dlo)
                    lo,dlo = mid,dm
                else
                    hi = mid
                end
                hi-lo < 2e-14 && break
            end
            r = (lo+hi)/2
            (isempty(extrema) || abs(r-extrema[end]) > 1e-10) && push!(extrema,r)
        end
        a,da = b,db
    end
    (pressure=pressure,slope=slope,ns=ns,bounds=vcat(0.0,extrema,top),extrema=extrema)
end

function density_roots(T,P,p)
    b = branches(T,p)
    roots = Float64[]
    for j in 1:length(b.bounds)-1
        lo,hi = b.bounds[j],b.bounds[j+1]
        b.slope((lo+hi)/2) > 0 || continue
        flo,fhi = b.pressure(lo)-P,b.pressure(hi)-P
        isfinite(flo) && isfinite(fhi) && flo <= 0 <= fhi || continue
        mid = (lo+hi)/2
        for it in 1:100
            mid = (lo+hi)/2
            fm = b.pressure(mid)-P
            if abs(fm) <= max(1e-12,1e-11*P)
                break
            end
            if fm > 0
                hi = mid
            else
                lo = mid
            end
            hi-lo <= 4eps(mid) && break
        end
        if abs(b.pressure(mid)-P) <= max(1e-5,1e-8*P) && b.slope(mid) > 0
            rho = mid*b.ns/NUMBER_FACTOR
            (isempty(roots) || abs(rho-roots[end]) > 1e-8*max(rho,1.0)) && push!(roots,rho)
        end
    end
    roots
end

function state(T,P,p,phase; dk=zeros(length(p.x),length(p.x)))
    phase in ("vapor","liquid","stable") || throw(ArgumentError("invalid phase"))
    roots = density_roots(T,P,p)
    isempty(roots) && return failed_state(T,length(p.x),"no_resolved_stable_density_root")
    ix = phase == "liquid" ? length(roots) : 1
    if phase == "stable"
        gs = [begin
            z = core(T,c*NUMBER_FACTOR,p.x,p.m,p.s,p.e,p.k)
            z.a+z.Z-1-log(z.Z)
        end for c in roots]
        ix = argmin(gs)
    end
    s = properties(T,roots[ix],p;dk=dk)
    merge(s,(density_roots_mol_m3=roots,pressure_residual_Pa=s.P_Pa-P,
             phase=phase,root_count=length(roots)))
end

function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    T,P = positive(T_K,"T_K"),positive(P_Pa,"P_Pa")
    p = parameters(x,m,sigma_A,epsilon_K,kij,molar_mass_g_mol)
    state(T,P,p,String(phase))
end

function phase_mu(T,P,p,phase)
    r = density_roots(T,P,p)
    isempty(r) && return nothing
    s = properties(T,phase == "liquid" ? r[end] : r[1],p)
    s.converged ? s : nothing
end

bubble_failure(status) = (P_Pa=NaN,y_vapor=[NaN,NaN],
    rho_liquid_mol_m3=NaN,rho_vapor_mol_m3=NaN,
    converged=false,status=status,iterations=0,fugacity_residual=Inf)

function pure_saturation(T,p)
    b = branches(T,p)
    length(b.extrema) >= 2 || return nothing
    pp = b.pressure.(b.extrema)
    low = max(1e-8,minimum(pp))
    high = maximum(pp)
    high > low > 0 || return nothing
    low += (high-low)*1e-10
    high -= (high-low)*1e-10
    function residual(lp)
        P = exp(lp)
        l = phase_mu(T,P,p,"liquid")
        v = phase_mu(T,P,p,"vapor")
        (l === nothing || v === nothing) && return nothing
        l.rho_mol_m3 > v.rho_mol_m3*(1+1e-6) || return nothing
        (f=l.lnphi[1]-v.lnphi[1],l=l,v=v,P=P)
    end
    previous = nothing
    oldlp = log(low)
    for lp in range(log(low),log(high),length=65)
        z = residual(lp)
        if z !== nothing
            if previous !== nothing && signbit(z.f) != signbit(previous.f)
                lo,hi,fl = oldlp,lp,previous.f
                for it in 1:85
                    mid = (lo+hi)/2
                    s = residual(mid)
                    s === nothing && return nothing
                    if abs(s.f) < 1e-9
                        return s
                    end
                    if signbit(s.f) == signbit(fl)
                        lo,fl = mid,s.f
                    else
                        hi = mid
                    end
                end
                return nothing
            end
            abs(z.f) < 1e-9 && return z
            previous,oldlp = z,lp
        end
    end
    nothing
end

logistic(v) = v >= 0 ? 1/(1+exp(-v)) : exp(v)/(1+exp(v))

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = positive(T_K,"T_K")
    p = parameters(x_liquid,m,sigma_A,epsilon_K,kij,molar_mass_g_mol)
    length(p.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    if minimum(p.x) == 0
        i = argmax(p.x)
        onep = parameters([1.0],[p.m[i]],[p.s[i]],[p.e[i]],zeros(1,1),[p.M[i]])
        z = pure_saturation(T,onep)
        z === nothing && return bubble_failure("no_resolved_pure_saturation")
        return (P_Pa=z.P,y_vapor=copy(p.x),rho_liquid_mol_m3=z.l.rho_mol_m3,
            rho_vapor_mol_m3=z.v.rho_mol_m3,converged=true,status="ok",
            iterations=0,fugacity_residual=abs(z.f))
    end
    function residual(lp,vv)
        -20 <= lp <= log(1e12) && abs(vv) <= 32 || return nothing
        P,y1 = exp(lp),logistic(vv)
        yp = merge(p,(x=[y1,1-y1],))
        l = phase_mu(T,P,p,"liquid")
        v = phase_mu(T,P,yp,"vapor")
        (l === nothing || v === nothing) && return nothing
        l.rho_mol_m3 > v.rho_mol_m3*(1+1e-5) || return nothing
        f = log.(p.x) .+ l.lnphi .- log.(yp.x) .- v.lnphi
        all(isfinite,f) || return nothing
        (f=f,l=l,v=v,y=yp.x,P=P)
    end
    d = diameters(T,p.s,p.e)
    scale = R*T/(NUMBER_FACTOR*pi/6*sum(p.x.*p.m.*d.^3))
    estimate = scale*0.01
    yestimate = 0.9
    l0 = phase_mu(T,100.0,p,"liquid")
    if l0 !== nothing && l0.rho_mol_m3 > 10
        logw = log.(p.x) .+ l0.lnphi
        a = maximum(logw)
        w = exp.(logw .- a)
        estimate = clamp(100exp(a)*sum(w),1e-3,1e10)
        yestimate = clamp(w[1]/sum(w),1e-9,1-1e-9)
    end
    starts = [(estimate*f,yestimate) for f in (1.0,0.5,2.0)]
    for f in (0.001,0.01,0.05,0.15,0.4), y in (yestimate,0.01,0.5,0.99)
        push!(starts,(scale*f,y))
    end
    best = Inf
    for (P0,y0) in starts
        lp,vv = log(P0),log(y0/(1-y0))
        for it in 1:65
            z = residual(lp,vv)
            z === nothing && break
            err = maximum(abs.(z.f))
            best = min(best,err)
            if err < 2e-8
                return (P_Pa=z.P,y_vapor=z.y,
                    rho_liquid_mol_m3=z.l.rho_mol_m3,
                    rho_vapor_mol_m3=z.v.rho_mol_m3,converged=true,
                    status="ok",iterations=it,fugacity_residual=err)
            end
            h = 2e-4
            zp,zm = residual(lp+h,vv),residual(lp-h,vv)
            yp,ym = residual(lp,vv+h),residual(lp,vv-h)
            if zp === nothing || zm === nothing || yp === nothing || ym === nothing
                break
            end
            j1,j2 = (zp.f-zm.f)/(2h),(yp.f-ym.f)/(2h)
            det = j1[1]*j2[2]-j1[2]*j2[1]
            isfinite(det) && abs(det) > 1e-15 || break
            dl = (-z.f[1]*j2[2]+z.f[2]*j2[1])/det
            dv = (-j1[1]*z.f[2]+j1[2]*z.f[1])/det
            fac = max(1.0,abs(dl)/2,abs(dv)/3)
            dl,dv = dl/fac,dv/fac
            accepted = false
            for ls in 0:14
                f = 0.5^ls
                zz = residual(lp+f*dl,vv+f*dv)
                if zz !== nothing && maximum(abs.(zz.f)) < err
                    lp += f*dl
                    vv += f*dv
                    accepted = true
                    break
                end
            end
            accepted || break
        end
    end
    merge(bubble_failure("bubble_iteration_failed_or_no_distinct_phases"),
          (fugacity_residual=best,))
end

# Database loading remains independent of thermodynamic calculation.
function read_database_pcsaft(q::NamedTuple)
    cf = get(q,:compound_file,joinpath(DATA,"COMPOUNDS_DATA_PC-SAFT_withASSO.data"))
    kf = get(q,:interaction_file,joinpath(DATA,"COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"))
    compounds = NamedTuple[]
    pairs = NamedTuple[]
    for line in eachline(cf)
        line = strip(line)
        (isempty(line) || startswith(line,"#")) && continue
        t = split(line;limit=9)
        length(t) >= 5 || throw(ArgumentError("malformed compound row"))
        name = String(t[1])
        any(c->c.name==name,compounds) && throw(ArgumentError("duplicate compound $name"))
        # The supplied file includes association columns; old five-column rows
        # are also accepted, but association is never activated.
        hasasso = length(t) >= 8 && tryparse(Int,t[6]) !== nothing
        af = hasasso ? parse(Int,t[6]) : 0
        ae = hasasso ? parse(Float64,t[7]) : 0.0
        av = hasasso ? parse(Float64,t[8]) : 0.0
        ref = hasasso ? (length(t)==9 ? String(t[9]) : "") : join(t[6:end]," ")
        c = (name=name,molmass=parse(Float64,t[2]),numseg=parse(Float64,t[3]),
            segdiam=parse(Float64,t[4]),segenerg=parse(Float64,t[5]),
            assoflag=af,assenerg=ae,assvol=av,ref=ref)
        all(v->isfinite(v)&&v>0,(c.molmass,c.numseg,c.segdiam,c.segenerg)) ||
            throw(ArgumentError("invalid parameters for $name"))
        push!(compounds,c)
    end
    for line in eachline(kf)
        line = strip(line)
        (isempty(line) || startswith(line,"#")) && continue
        t = split(line;limit=5)
        length(t) >= 4 || throw(ArgumentError("malformed interaction row"))
        a,b = String(t[1]),String(t[2])
        any(c->Set((c.name1,c.name2))==Set((a,b)),pairs) &&
            throw(ArgumentError("duplicate interaction pair"))
        aa,bb = parse(Float64,t[3]),parse(Float64,t[4])
        isfinite(aa) && isfinite(bb) || throw(ArgumentError("nonfinite interaction"))
        push!(pairs,(name1=a,name2=b,a=aa,b=bb,ref=length(t)==5 ? String(t[5]) : ""))
    end
    (converged=true,compdatabase=compounds,compdatabase_interac=pairs)
end

const DEFAULT_DATABASE = read_database_pcsaft((;))

function selected(q)
    db = get(q,:database,DEFAULT_DATABASE)
    names = strip.(String.(collect(q.species)))
    isempty(names) && throw(ArgumentError("empty species list"))
    length(unique(names)) == length(names) || throw(ArgumentError("duplicate species"))
    rows = NamedTuple[]
    for name in names
        ix = findfirst(c->c.name==name,db.compdatabase)
        ix === nothing && throw(ArgumentError("species $name absent from selected database"))
        push!(rows,db.compdatabase[ix])
    end
    rows,db
end

function extract_species_prop(q::NamedTuple)
    rows,_ = selected(q)
    out = [merge(c,(x=-99.0,assoflag=-99,assenerg=-99.0,assvol=-99.0)) for c in rows]
    (converged=true,species_prop=out)
end

function source_parameters(q,T)
    rows,db = selected(q)
    n = length(rows)
    k,dk = zeros(n,n),zeros(n,n)
    for i in 1:n
        rows[i].assoflag == 0 || throw(ArgumentError("association is unfinished and unsupported"))
        for j in i+1:n
            ix = findfirst(c->(c.name1==rows[i].name && c.name2==rows[j].name) ||
                (c.name2==rows[i].name && c.name1==rows[j].name),db.compdatabase_interac)
            ix === nothing && throw(ArgumentError("missing interaction for $(rows[i].name), $(rows[j].name)"))
            r = db.compdatabase_interac[ix]
            k[i,j] = k[j,i] = r.a+r.b*1e-4*T
            dk[i,j] = dk[j,i] = r.b*1e-4
        end
    end
    p = parameters(q.x,[c.numseg for c in rows],[c.segdiam for c in rows],
        [c.segenerg for c in rows],k,[1000c.molmass for c in rows])
    p,dk
end

function source_phase(q)
    phase = String(get(q,:phase,"liquid"))
    phase in ("liquid","vapor") || throw(ArgumentError("source phase must be liquid or vapor"))
    phase
end

function native(s)
    merge(s,(P=s.P_Pa,Psaft=s.P_Pa,T=s.T_K,rho=s.rho_kg_m3,rho_MKSA=s.rho_kg_m3,
        ares=s.Ares_J_mol,a_res=s.Ares_J_mol,ln_phi_k=s.lnphi,
        ln_phi=s.lnphi,hressRT=s.Hres_J_mol/(R*s.T_K)))
end

function pcsaft_PT(q::NamedTuple)
    T,P = positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa")
    p,dk = source_parameters(q,T)
    native(state(T,P,p,source_phase(q);dk=dk))
end

function pcsaft_rhoT(q::NamedTuple)
    source_phase(q)
    T,rho = positive(q.T_K,"T_K"),positive(q.rho_kg_m3,"rho_kg_m3")
    p,dk = source_parameters(q,T)
    c = rho/(sum(p.x.*p.M)/1000)
    s = properties(T,c,p;dk=dk)
    s.eta < ETA_MAX || throw(DomainError(s.eta,"exceeds close packing"))
    native(s)
end

P_pcsaft_rho(q::NamedTuple) = pcsaft_rhoT(q)
Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)

function P_pcsaft_eta(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    eta = positive(q.eta,"eta")
    eta < ETA_MAX || throw(ArgumentError("eta exceeds close packing"))
    p,dk = source_parameters(q,T)
    d = diameters(T,p.s,p.e)
    c = 6eta/(pi*sum(p.x.*p.m.*d.^3)*NUMBER_FACTOR)
    native(properties(T,c,p;dk=dk))
end

function pcsaft_Prho(q::NamedTuple)
    source_phase(q)
    P,rho = positive(q.P_Pa,"P_Pa"),positive(q.rho_kg_m3,"rho_kg_m3")
    guess = positive(get(q,:T_guess_K,273.0),"T_guess_K")
    bounds = get(q,:T_bounds_K,(0.01,1e6))
    lo,hi = positive(bounds[1],"lower T bound"),positive(bounds[2],"upper T bound")
    hi > lo || throw(ArgumentError("invalid T bounds"))
    function f(T)
        p,_ = source_parameters(q,T)
        c = rho/(sum(p.x.*p.M)/1000)
        z = core(T,c*NUMBER_FACTOR,p.x,p.m,p.s,p.e,p.k)
        z.eta < ETA_MAX || return NaN
        c*R*T*z.Z-P
    end
    # Validate names and composition before attempting the inversion.
    source_parameters(q,guess)
    grid = sort!(unique(vcat(exp.(range(log(lo),log(hi),length=500)),
                              clamp(guess,lo,hi))))
    candidates = Tuple{Float64,Float64}[]
    a,fa = grid[1],f(grid[1])
    for b in grid[2:end]
        fb = f(b)
        if isfinite(fa) && isfinite(fb) && (fa == 0 || fb == 0 || signbit(fa)!=signbit(fb))
            push!(candidates,(a,b))
        end
        a,fa = b,fb
    end
    isempty(candidates) && return native(failed_state(NaN,length(q.x),"temperature_not_bracketed"))
    sort!(candidates;by=v->abs(log(sqrt(v[1]*v[2])/guess)))
    a,b = first(candidates)
    fa = f(a)
    t = (a+b)/2
    for it in 1:100
        t = (a+b)/2
        ft = f(t)
        if abs(ft) <= max(1e-5,1e-9*P)
            s = pcsaft_rhoT(merge(q,(T_K=t,)))
            return merge(s,(iterations=it,pressure_residual_Pa=ft))
        end
        if signbit(ft)==signbit(fa)
            a,fa = t,ft
        else
            b = t
        end
    end
    native(failed_state(t,length(q.x),"temperature_iteration_limit"))
end
Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function legacy_enthalpy(q::NamedTuple)
    T,P = positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa")
    phase = source_phase(q)
    p,_ = source_parameters(q,T)
    h = 1e-4*T
    s = state(T,P,p,phase)
    s1,s2 = state(T-h,P,p,phase),state(T+h,P,p,phase)
    ok = s.converged && s1.converged && s2.converged
    hres = ok ? -(s2.Ares_J_mol-s1.Ares_J_mol)/(2h*R)+s.Z-1 : NaN
    (converged=ok,hressRT=hres,status=ok ? "source_formula" : "density_failure")
end

function alphaV(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    s = pcsaft_PT(q)
    a = pcsaft_PT(merge(q,(T_K=T*(1-1e-4),)))
    b = pcsaft_PT(merge(q,(T_K=T*(1+1e-4),)))
    ok = s.converged && a.converged && b.converged
    (converged=ok,alpha_V=ok ? -(b.rho-a.rho)/(2e-4*T*s.rho) : NaN,
     rho=s.rho,status=ok ? "ok" : "density_failure")
end

include("Correlations.jl")

function cpcv_ssound(q::NamedTuple)
    s = pcsaft_PT(q)
    s.converged || return (converged=false,rho=NaN,Cp=NaN,Cv=NaN,ssound=NaN,status=s.status)
    T,rho = q.T_K,s.rho
    p,_ = source_parameters(q,T)
    hT,hr = 1e-3*T,1e-3*rho
    a = pcsaft_rhoT(merge(q,(rho_kg_m3=rho,T_K=T-hT,)))
    b = pcsaft_rhoT(merge(q,(rho_kg_m3=rho,T_K=T+hT,)))
    c = pcsaft_rhoT(merge(q,(rho_kg_m3=rho-hr,)))
    d = pcsaft_rhoT(merge(q,(rho_kg_m3=rho+hr,)))
    at2 = (b.ares-2s.ares+a.ares)/hT^2
    pr = (d.P-c.P)/(2hr)
    pt = (b.P-a.P)/(2hT)
    kt = 1/(rho*pr)
    alpha = kt*pt
    cp0 = sum(p.x[i]*ideal_cp(strip(String(q.species[i])),T) for i in eachindex(p.x))
    cv = cp0-R-T*at2
    rule = get(q,:molar_mass_rule,"source")
    rule in ("source","mole") || throw(ArgumentError("molar_mass_rule must be source or mole"))
    M = rule == "source" ? sum(p.M)/length(p.M)/1000 : sum(p.x.*p.M)/1000
    cp = cv+T*alpha^2/(kt*rho)*M
    speed2 = cp/cv/(kt*rho)
    ok = all(isfinite,(cp,cv,speed2,kt)) && kt>0 && cv>0 && cp>0 && speed2>0
    (converged=ok,rho=rho,Cp=cp,Cv=cv,ssound=ok ? sqrt(speed2) : NaN,
     Cp0_idealgas=cp0,k_T=kt,alpha=alpha,
     status=ok ? "ok" : "unstable_or_nonphysical_caloric_state",
     molar_mass_rule=rule)
end

function univ_cst(q::NamedTuple)
    (converged=true,a=permutedims(AC),b=permutedims(BC))
end

function intext_linear(q::NamedTuple)
    x,y = Float64.(q.x),Float64.(q.y)
    length(x)==length(y) && length(x)>=2 || throw(ArgumentError("invalid interpolation arrays"))
    all(isfinite,x) && all(isfinite,y) && all(diff(x).>0) ||
        throw(ArgumentError("grid must be finite and strictly increasing"))
    x0 = Float64(q.x0)
    isfinite(x0) || throw(ArgumentError("nonfinite interpolation point"))
    i = clamp(searchsortedlast(x,x0),1,length(x)-1)
    a = (y[i+1]-y[i])/(x[i+1]-x[i])
    (converged=true,y0=y[i]+a*(x0-x[i]),dydx0=a,d2ydx20=0.0,
     extrapolated=x0<x[1] || x0>x[end])
end

function resol_sys2x2(q::NamedTuple)
    A,B = q.A,q.B
    size(A)==(2,2) && length(B)==2 || throw(ArgumentError("expected 2x2 system"))
    all(isfinite,A) && all(isfinite,B) || throw(ArgumentError("nonfinite linear system"))
    det = A[1,1]*A[2,2]-A[2,1]*A[1,2]
    det==0 && return (converged=false,X=[NaN,NaN],det=det)
    X = [(B[1]*A[2,2]-B[2]*A[1,2])/det,(A[1,1]*B[2]-A[2,1]*B[1])/det]
    (converged=all(isfinite,X),X=X,det=det)
end

function binary_N2CH4_demo(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    p,_ = source_parameters(q,T)
    z = bubble_point(T,p.x,p.m,p.s,p.e,p.M,p.k)
    merge(z,(P=z.P_Pa,P_bar=z.P_Pa/1e5,x=copy(p.x),y=z.y_vapor))
end

function paper_alkane_parameters(q::NamedTuple)
    M = positive(q.molar_mass_g_mol,"molar_mass_g_mol")
    M >= 16.043 || throw(ArgumentError("Appendix B domain begins at methane"))
    u,v = (M-16.043)/M,(M-2*16.043)/M
    sigma = 3.7039-0.3226*u+0.6907*u*v
    ratio = 0.06233-0.02236*u-0.01563*u*v
    energy = 150.03+80.68*u+38.96*u*v
    (converged=true,m=ratio*M,sigma_A=sigma,epsilon_K=energy,m_over_M=ratio)
end

function reference_parameters(q::NamedTuple)
    file = get(q,:reference_file,joinpath(DATA,"gross2001_table2.csv"))
    lines = readlines(file)
    rows = NamedTuple[]
    for line in lines[2:end]
        isempty(strip(line)) && continue
        t = split(line,',')
        push!(rows,(name=t[1],molar_mass_g_mol=parse(Float64,t[2]),
            m=parse(Float64,t[3]),sigma_A=parse(Float64,t[4]),
            epsilon_K=parse(Float64,t[5]),T_min_K=parse(Float64,t[6]),
            T_max_K=parse(Float64,t[7])))
    end
    names = get(q,:species,[r.name for r in rows])
    out = NamedTuple[]
    for name in names
        i = findfirst(r->r.name==name,rows)
        i === nothing && throw(ArgumentError("unknown reference compound $name"))
        push!(out,rows[i])
    end
    (converged=true,parameters=out)
end

include("Utilities.jl")

end