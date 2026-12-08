module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho, alphaV, cp_solid
export cp0_idealgas_joback, cpcv_ssound, read_database_pcsaft
export extract_species_prop, univ_cst, intext_linear, resol_sys2x2
export binary_N2CH4_demo, pcsaft_demo, paper_parameters, alkane_parameters

const R = 8.31446261815324
const Navo = 6.0221413e23
const angstrom_meter = 1e-10
const kB = R / Navo
const onebar_in_Pa = 1e5
const onekgm3_in_gcm3 = 1e-3
const ETAMAX = pi / (3sqrt(2.0)) - 1e-8
const ROOT = normpath(joinpath(@__DIR__, ".."))

# Rows correspond to polynomial powers 0:6; columns to 0,1,2.
const A = [
 0.9105631445 -0.3084016918 -0.0906148351;
 0.6361281449 0.1860531159 0.4527842806;
 2.6861347891 -2.5030047259 0.5962700728;
 -26.547362491 21.419793629 -1.7241829131;
 97.759208784 -65.255885330 -4.1302112531;
 -159.59154087 83.318680481 13.776631870;
 91.297774084 -33.746922930 -8.6728470368
]
const B = [
 0.7240946941 -0.5755498075 0.0976883116;
 2.2382791861 0.6995095521 -0.2557574982;
 -4.0025849485 3.8925673390 -9.1558561530;
 -21.003576815 -17.215471648 20.642075974;
 26.855641363 192.67226447 -38.804430052;
 206.55133841 -161.82646165 93.626774077;
 -355.60235612 -165.20769346 -29.666905585
]

struct NumericalFailure <: Exception
    message::String
end
Base.showerror(io::IO, e::NumericalFailure) = print(io, e.message)

# Local first-order forward differentiation, with no package dependency.
# Only arithmetic needed by the supplied Helmholtz equations is implemented.
struct Jet
    v::Float64
    d::Vector{Float64}
end
function variable(v, i, n)
    d = zeros(n)
    d[i] = 1.0
    Jet(Float64(v), d)
end
Base.:+(a::Jet, b::Jet) = Jet(a.v+b.v, a.d+b.d)
Base.:+(a::Jet, b::Real) = Jet(a.v+b, copy(a.d))
Base.:+(a::Real, b::Jet) = b+a
Base.:-(a::Jet) = Jet(-a.v, -a.d)
Base.:-(a::Jet, b::Jet) = a+(-b)
Base.:-(a::Jet, b::Real) = a+(-b)
Base.:-(a::Real, b::Jet) = a+(-b)
Base.:*(a::Jet, b::Jet) = Jet(a.v*b.v, b.v*a.d+a.v*b.d)
Base.:*(a::Jet, b::Real) = Jet(a.v*b, b*a.d)
Base.:*(a::Real, b::Jet) = b*a
Base.:/(a::Jet, b::Jet) = Jet(a.v/b.v, (a.d-(a.v/b.v)*b.d)/b.v)
Base.:/(a::Jet, b::Real) = Jet(a.v/b, a.d/b)
Base.:/(a::Real, b::Jet) = Jet(a/b.v, (-a/b.v^2)*b.d)
Base.:^(a::Jet, p::Integer) = p == 0 ? Jet(1.0, zeros(length(a.d))) :
    Jet(a.v^p, (p*a.v^(p-1))*a.d)
Base.exp(a::Jet) = Jet(exp(a.v), exp(a.v)*a.d)
Base.log(a::Jet) = Jet(log(a.v), a.d/a.v)
Base.log1p(a::Jet) = Jet(log1p(a.v), a.d/(1+a.v))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}       # kg/mol; unused by pressure-only interface
    ka::Matrix{Float64}
    kb::Matrix{Float64}         # kij(T) = ka + kb*1e-4*T
end

function positive(v, name)
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$name must be finite and positive"))
    z
end
function composition(x, n)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    length(x) == n && n > 0 || throw(ArgumentError("inconsistent component dimensions"))
    y = Float64.(x)
    all(isfinite, y) && all(t -> t >= 0, y) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    s = sum(y)
    abs(s-1) <= 1e-10 || throw(ArgumentError("mole fractions must sum to one"))
    y / s
end
function interaction(k, n, name)
    k isa AbstractMatrix && size(k) == (n,n) ||
        throw(ArgumentError("$name must be an n by n matrix"))
    z = Float64.(k)
    all(isfinite, z) || throw(ArgumentError("$name contains nonfinite values"))
    maximum(abs.(z-transpose(z))) <= 1e-12 ||
        throw(ArgumentError("$name must be symmetric"))
    maximum(abs.([z[i,i] for i in 1:n])) <= 1e-12 ||
        throw(ArgumentError("$name must have zero diagonal"))
    (z+transpose(z))/2
end
function model(m, sigma, epsilon, masses, kij; kb=nothing)
    m isa AbstractVector || throw(ArgumentError("m must be a vector"))
    n = length(m)
    n > 0 || throw(ArgumentError("at least one component is required"))
    all(v -> v isa AbstractVector && length(v) == n, (sigma,epsilon,masses)) ||
        throw(ArgumentError("parameter vectors must have equal lengths"))
    mm = [positive(v,"m") for v in m]
    ss = [positive(v,"sigma_A") for v in sigma]
    ee = [positive(v,"epsilon_K") for v in epsilon]
    ww = [positive(v,"molar_mass_g_mol")/1000 for v in masses]
    kk = interaction(kij,n,"kij")
    bb = kb === nothing ? zeros(n,n) : interaction(kb,n,"kb")
    Model(mm,ss,ee,ww,kk,bb)
end
function phase_name(phase; stable=true)
    p = String(phase)
    allowed = stable ? ("vapor","liquid","stable") : ("vapor","liquid")
    p in allowed || throw(ArgumentError("phase must be one of $(allowed)"))
    p
end
function diameters(T, p::Model)
    [p.sigma[i]*(1-0.12exp(-3p.epsilon[i]/T)) for i in eachindex(p.m)]
end
function moment3(T, x, p)
    d = diameters(T,p)
    sum(x[i]*p.m[i]*d[i]^3 for i in eachindex(x))
end

# T, number density n in molecules/angstrom^3, and unconstrained x
# may be Float64 or Jet. Composition derivatives hold n and T fixed.
function kernel(T, n, x, p::Model)
    nc = length(x)
    d = diameters(T,p)
    s0 = sum(x[i]*p.m[i] for i in 1:nc)
    s1 = sum(x[i]*p.m[i]*d[i] for i in 1:nc)
    s2 = sum(x[i]*p.m[i]*d[i]^2 for i in 1:nc)
    s3 = sum(x[i]*p.m[i]*d[i]^3 for i in 1:nc)
    eta = (pi/6)*n*s3
    u = 1-eta
    z2 = (pi/6)*n*s2
    aa = 3s1*s2/(s0*s3)
    bb = s2^3/(s0*s3^2)
    # Algebraically identical to A.6; avoids divisions by tiny density.
    ahs = aa*eta/u + bb*eta/u^2 + (bb-1)*log1p(-eta)
    Zhs = eta/u + aa*eta/u^2 + (3-eta)*bb*eta^2/u^3
    g = [1/u + (d[i]/2)*3z2/u^2 + (d[i]/2)^2*2z2^2/u^3 for i in 1:nc]
    rg = [eta/u^2 + (d[i]/2)*(3z2/u^2+6z2*eta/u^3) +
          (d[i]/2)^2*(4z2^2/u^3+6z2^2*eta/u^4) for i in 1:nc]
    ahc = s0*ahs - sum(x[i]*(p.m[i]-1)*log(g[i]) for i in 1:nc)
    Zhc = s0*Zhs - sum(x[i]*(p.m[i]-1)*rg[i]/g[i] for i in 1:nc)
    C1 = 1/(1+s0*(8eta-2eta^2)/u^4+
        (1-s0)*(20eta-27eta^2+12eta^3-2eta^4)/(u^2*(2-eta)^2))
    C2 = -C1^2*(s0*(-4eta^2+20eta+8)/u^5+
        (1-s0)*(2eta^3+12eta^2-48eta+40)/(u^3*(2-eta)^3))
    I1 = 0.0
    I2 = 0.0
    D1 = 0.0
    D2 = 0.0
    for j in 0:6
        aj = A[j+1,1]+(s0-1)/s0*A[j+1,2]+(s0-1)*(s0-2)/s0^2*A[j+1,3]
        bj = B[j+1,1]+(s0-1)/s0*B[j+1,2]+(s0-1)*(s0-2)/s0^2*B[j+1,3]
        power = eta^j
        I1 = I1+aj*power
        I2 = I2+bj*power
        D1 = D1+(j+1)*aj*power
        D2 = D2+(j+1)*bj*power
    end
    E1 = 0.0
    E2 = 0.0
    for i in 1:nc, j in 1:nc
        sigma = (p.sigma[i]+p.sigma[j])/2
        eps = sqrt(p.epsilon[i]*p.epsilon[j])*
            (1-p.ka[i,j]-p.kb[i,j]*1e-4*T)
        w = x[i]*x[j]*p.m[i]*p.m[j]*sigma^3
        E1 = E1+w*eps/T
        E2 = E2+w*(eps/T)^2
    end
    adisp = -2pi*n*I1*E1-pi*n*s0*C1*I2*E2
    Zdisp = -2pi*n*D1*E1-pi*n*s0*(C1*D2+C2*eta*I2)*E2
    (a=ahc+adisp, Z=1+Zhc+Zdisp, eta=eta, ahc=ahc, adisp=adisp,
     ahs=ahs, Zhc=Zhc, Zdisp=Zdisp, gii_hs=g, d=d,
     m_bar=s0, I_1=I1, I_2=I2, C_1=C1, C_2=C2)
end

function density_domain(T, rho, x, p)
    positive(T,"T_K")
    positive(rho,"rho_mol_m3")
    eta = (pi/6)*rho*Navo*1e-30*moment3(T,x,p)
    0 < eta < ETAMAX ||
        throw(ArgumentError("packing fraction must be between zero and closest packing"))
    eta
end
function raw_pressure(T, rho, x, p)
    c = kernel(T,rho*Navo*1e-30,x,p)
    (P=R*T*rho*c.Z, c=c)
end
function pressure_eta(T, eta, x, p)
    rho = 6eta/(pi*moment3(T,x,p)*Navo*1e-30)
    raw_pressure(T,rho,x,p).P
end
function slope_eta(T, eta, x, p)
    h = min(max(eta*2e-5,1e-13), (ETAMAX-eta)/4, eta/4)
    (pressure_eta(T,eta+h,x,p)-pressure_eta(T,eta-h,x,p))/(2h)
end
function bisect(f, lo, hi; rtol=1e-11, atol=1e-7, maxiter=120)
    fl = f(lo)
    fh = f(hi)
    isfinite(fl) && isfinite(fh) && fl*fh <= 0 ||
        throw(NumericalFailure("invalid numerical bracket"))
    fl == 0 && return lo
    fh == 0 && return hi
    for it in 1:maxiter
        mid = (lo+hi)/2
        fm = f(mid)
        isfinite(fm) || throw(NumericalFailure("nonfinite bracket evaluation"))
        abs(fm) <= atol && return mid
        abs(hi-lo) <= rtol*max(abs(mid),floatmin(Float64)) && return mid
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    throw(NumericalFailure("bisection iteration limit"))
end

# Detect pressure roots, augmenting sign brackets with stationary points.
# Mechanically unstable roots are discarded. A single homogeneous root is
# permitted for either requested branch.
function density_roots(T, P, x, p)
    v = moment3(T,x,p)
    idealeta = (pi/6)*(P/(R*T))*Navo*1e-30*v
    grid = sort!(unique!(vcat(
        collect(10.0 .^ range(-15,log10(0.02),length=100)),
        collect(range(0.02,ETAMAX,length=360)),
        [clamp(idealeta,1e-15,ETAMAX)])))
    f(e) = pressure_eta(T,e,x,p)-P
    values = f.(grid)
    # A pair of roots close to a critical point can share a coarse interval.
    # Insert extrema found from derivative sign changes before root bracketing.
    slopes = [slope_eta(T,e,x,p) for e in grid]
    extrema = Float64[]
    for i in 1:length(grid)-1
        if isfinite(slopes[i]) && isfinite(slopes[i+1]) &&
           slopes[i]*slopes[i+1] < 0
            s(e) = slope_eta(T,e,x,p)
            push!(extrema,bisect(s,grid[i],grid[i+1];atol=1e-5))
        end
    end
    if !isempty(extrema)
        grid = sort!(unique!(vcat(grid,extrema)))
        values = f.(grid)
    end
    candidates = Float64[]
    tol = max(1e-7,P*1e-11)
    for i in eachindex(grid)
        abs(values[i]) <= tol && push!(candidates,grid[i])
    end
    for i in 1:length(grid)-1
        if isfinite(values[i]) && isfinite(values[i+1]) &&
           values[i]*values[i+1] < 0
            e = bisect(f,grid[i],grid[i+1];atol=tol)
            push!(candidates,e)
        end
    end
    # Newton seeds also cover exceptionally dilute roots below the log grid.
    for seed in (clamp(idealeta,1e-20,ETAMAX),0.5)
        e = seed
        for it in 1:80
            fe = f(e)
            if abs(fe) <= tol
                push!(candidates,e)
                break
            end
            df = slope_eta(T,e,x,p)
            isfinite(df) && df != 0 || break
            en = e-fe/df
            0 < en < ETAMAX || break
            abs(en-e) <= 1e-14*e && break
            e = en
        end
    end
    sort!(candidates)
    kept = Float64[]
    for e in candidates
        if slope_eta(T,e,x,p) > 0 &&
           abs(f(e))/P <= 1e-8 &&
           (isempty(kept) || abs(e-kept[end]) > 1e-7*max(e,kept[end]))
            push!(kept,e)
        end
    end
    [6e/(pi*v*Navo*1e-30) for e in kept]
end

function thermodynamics(T, rho, x, p; caloric=true)
    nc = length(x)
    n = rho*Navo*1e-30
    nd = nc+2
    nj = variable(n,1,nd)
    tj = variable(T,2,nd)
    xj = [variable(x[i],i+2,nd) for i in 1:nc]
    c = kernel(tj,nj,xj,p)
    a = c.a.v
    Z = c.Z.v
    gx = c.a.d[3:end]
    mu = a+Z-1 .+ gx .- sum(x.*gx)
    lnphi = Z > 0 ? mu .- log(Z) : fill(NaN,nc)
    hRT = -T*c.a.d[2]+Z-1
    # Public reference entropy is residual at fixed volume/density.
    svR = -a-T*c.a.d[2]
    spR = Z > 0 ? svR+log(Z) : NaN
    (rho_mol_m3=rho, rho_kg_m3=rho*sum(x.*p.mass), Z=Z,
     Ares_J_mol=R*T*a, Hres_J_mol=R*T*hRT,
     Sres_J_mol_K=R*svR, Sres_PT_J_mol_K=R*spR,
     a_reduced=a, hressRT=hRT, muskT_k=mu, lnphi=lnphi,
     phi=exp.(lnphi), eta=c.eta.v,
     Gres_J_mol=Z > 0 ? R*T*(a+Z-1-log(Z)) : NaN,
     da_dn=c.a.d[1], da_dT=c.a.d[2])
end
function failed_state(n, message)
    (rho_mol_m3=NaN,rho_kg_m3=NaN,Z=NaN,Ares_J_mol=NaN,
     Hres_J_mol=NaN,Sres_J_mol_K=NaN,Sres_PT_J_mol_K=NaN,
     a_reduced=NaN,hressRT=NaN,muskT_k=fill(NaN,n),
     lnphi=fill(NaN,n),phi=fill(NaN,n),eta=NaN,Gres_J_mol=NaN,
     da_dn=NaN,da_dT=NaN,converged=false,message=message,
     root_count=0,pressure_residual_Pa=NaN)
end
function state(T, P, x, p, phase)
    positive(T,"T_K")
    positive(P,"P_Pa")
    phase_name(phase)
    roots = density_roots(T,P,x,p)
    isempty(roots) && return failed_state(length(x),"no mechanically stable pressure root")
    rr = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        gs = [thermodynamics(T,r,x,p).Gres_J_mol for r in roots]
        roots[argmin(gs)]
    end
    t = thermodynamics(T,rr,x,p)
    resid = raw_pressure(T,rr,x,p).P-P
    ok = isfinite(t.Z) && t.Z > 0 && all(isfinite,t.lnphi) &&
        abs(resid) <= max(1e-6,P*1e-8)
    merge(t,(converged=ok,message=ok ? "" : "invalid final state",
             root_count=length(roots),pressure_residual_Pa=resid))
end

"""
Evaluate a nonassociating PC-SAFT state using explicit parameters.
Sres_J_mol_K uses the fixed-density reference of the supplied public table.
Sres_PT_J_mol_K adds R*log(Z), as in Gross & Sadowski A.48.
"""
function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    p = model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    xx = composition(x,length(p.m))
    state(positive(T_K,"T_K"),positive(P_Pa,"P_Pa"),xx,p,phase_name(phase))
end
function evaluate_pressure(T_K,rho_mol_m3,x,m,sigma_A,epsilon_K,kij)
    p = model(m,sigma_A,epsilon_K,ones(length(m)),kij)
    xx = composition(x,length(p.m))
    T = positive(T_K,"T_K")
    rho = positive(rho_mol_m3,"rho_mol_m3")
    eta = density_domain(T,rho,xx,p)
    s = raw_pressure(T,rho,xx,p)
    ok = isfinite(s.P) && isfinite(s.c.a) && isfinite(s.c.Z)
    (P_Pa=s.P,Z=s.c.Z,Ares_J_mol=R*T*s.c.a,converged=ok,eta=eta)
end

function logsumexp(v)
    a = maximum(v)
    a+log(sum(exp.(v .- a)))
end
function logistic(t)
    t >= 0 ? 1/(1+exp(-t)) : exp(t)/(1+exp(t))
end

# At specified pressure solve the normalized incipient-vapor composition.
# Return log(sum(x_i*phiL_i/phiV_i)); zero is the bubble condition.
function bubble_residual(T,P,x,p,y0)
    l = state(T,P,x,p,"liquid")
    l.converged || return nothing
    active = findall(t -> t > 0,x)
    y = copy(y0)
    length(active) == 1 && (y = copy(x))
    lx = [x[i] > 0 ? log(x[i]) : -Inf for i in 1:2]
    lastdelta = Inf
    v = nothing
    for it in 1:100
        v = state(T,P,y,p,"vapor")
        v.converged || return nothing
        l.rho_mol_m3 > v.rho_mol_m3*(1+1e-5) || return nothing
        w = lx+l.lnphi-v.lnphi
        f = logsumexp(w)
        yn = exp.(w .- f)
        delta = maximum(abs.(yn-y))
        if delta < 2e-10
            return (f=f,y=yn,l=l,v=v,composition_residual=delta)
        end
        # Underrelaxation prevents composition oscillations.
        damping = delta > lastdelta ? 0.25 : 0.7
        y = (1-damping)*y+damping*yn
        y /= sum(y)
        lastdelta = delta
    end
    nothing
end
function bubble_model(T,x,p)
    T = positive(T,"T_K")
    length(x) == 2 || throw(ArgumentError("bubble point requires exactly two components"))
    x = composition(x,2)
    scale = R*T/(Navo*1e-30*moment3(T,x,p))
    ps = exp.(range(log(max(scale*1e-12,1e-9)),log(scale*20),length=180))
    y = copy(x)
    # A volatile-rich initial vapor helps the Titan binary.
    if all(t -> t > 0,x)
        vol = [p.epsilon[i] for i in 1:2]
        j = argmin(vol)
        y[j] = 0.999
        y[3-j] = 0.001
    end
    prev = nothing
    for P in ps
        r = bubble_residual(T,P,x,p,y)
        r === nothing && continue
        y = r.y
        if abs(r.f) < 1e-9
            return bubble_result(P,r,0)
        end
        if prev !== nothing && prev.r.f*r.f < 0
            lo,hi = prev.P,P
            rl,rh = prev.r,r
            for it in 1:90
                mid = sqrt(lo*hi)
                rm = bubble_residual(T,mid,x,p,(rl.y+rh.y)/2)
                rm === nothing && break
                if abs(rm.f) < 1e-9 && rm.composition_residual < 1e-8
                    return bubble_result(mid,rm,it)
                end
                if signbit(rm.f) == signbit(rl.f)
                    lo,rl = mid,rm
                else
                    hi,rh = mid,rm
                end
            end
        end
        prev = (P=P,r=r)
    end
    (P_Pa=NaN,y_vapor=fill(NaN,2),rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN,converged=false,
     message="no separated liquid-vapor bubble bracket found",
     fugacity_residual=NaN,iterations=0)
end
function bubble_result(P,r,it)
    f = r.l.lnphi-r.v.lnphi
    # Log component equality, omitting components absent from both phases.
    resid = abs(r.f)
    (P_Pa=P,y_vapor=r.y/sum(r.y),
     rho_liquid_mol_m3=r.l.rho_mol_m3,rho_vapor_mol_m3=r.v.rho_mol_m3,
     converged=resid < 1e-8,message="",fugacity_residual=resid,iterations=it)
end
function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    p = model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    bubble_model(T_K,x_liquid,p)
end

# Source database adapters. Unlike the original fixed-column reader, all
# association columns and the actual reference text are retained.
function data_lines(path)
    [strip(s) for s in readlines(path) if !isempty(strip(s)) &&
        !startswith(strip(s),"#")]
end
function load_database(compounds_path,interaction_path)
    compounds = Dict{String,NamedTuple}()
    for line in data_lines(compounds_path)
        v = split(line)
        length(v) >= 8 || throw(ArgumentError("malformed compound row"))
        name = String(v[1])
        haskey(compounds,name) && throw(ArgumentError("duplicate compound $name"))
        compounds[name] = (name=name,molmass=parse(Float64,v[2]),
            numseg=parse(Float64,v[3]),segdiam=parse(Float64,v[4]),
            segenerg=parse(Float64,v[5]),assoflag=parse(Int,v[6]),
            assenerg=parse(Float64,v[7]),assvol=parse(Float64,v[8]),
            ref=join(v[9:end]," "))
    end
    interactions = Dict{Tuple{String,String},NamedTuple}()
    for line in data_lines(interaction_path)
        v = split(line)
        length(v) >= 4 || throw(ArgumentError("malformed interaction row"))
        names = sort(String.(v[1:2]))
        key = (names[1],names[2])
        haskey(interactions,key) && throw(ArgumentError("duplicate unordered interaction $key"))
        interactions[key] = (name1=String(v[1]),name2=String(v[2]),
            a=parse(Float64,v[3]),b=parse(Float64,v[4]),ref=join(v[5:end]," "))
    end
    (compdatabase=compounds,compdatabase_interac=interactions)
end
function read_database_pcsaft(q::NamedTuple)
    cp = get(q,:compounds_path,joinpath(ROOT,"DATABASE_PCSAFT",
        "COMPOUNDS_DATA_PC-SAFT_withASSO.data"))
    ip = get(q,:interaction_path,joinpath(ROOT,"DATABASE_PCSAFT",
        "COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"))
    merge(load_database(cp,ip),(converged=true,))
end
const DEFAULT_DATABASE = load_database(
    joinpath(ROOT,"DATABASE_PCSAFT","COMPOUNDS_DATA_PC-SAFT_withASSO.data"),
    joinpath(ROOT,"DATABASE_PCSAFT","COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"))

function source_names(q)
    hasproperty(q,:species) && q.species isa AbstractVector ||
        throw(ArgumentError("species must be a vector of source compound names"))
    names = strip.(String.(q.species))
    !isempty(names) && length(unique(names)) == length(names) ||
        throw(ArgumentError("species must be nonempty and distinct"))
    names
end
function source_props(q)
    names = source_names(q)
    db = get(q,:database,DEFAULT_DATABASE)
    [haskey(db.compdatabase,n) ? db.compdatabase[n] :
        throw(ArgumentError("species $n is absent from supplied source database")) for n in names]
end
function source_model(q)
    names = source_names(q)
    props = source_props(q)
    db = get(q,:database,DEFAULT_DATABASE)
    nc = length(names)
    ka = zeros(nc,nc)
    kb = zeros(nc,nc)
    for i in 1:nc, j in i+1:nc
        ns = sort([names[i],names[j]])
        key = (ns[1],ns[2])
        haskey(db.compdatabase_interac,key) ||
            throw(ArgumentError("missing source interaction for $key"))
        v = db.compdatabase_interac[key]
        ka[i,j] = ka[j,i] = v.a
        kb[i,j] = kb[j,i] = v.b
    end
    any(s -> s.assoflag != 0,props) &&
        throw(ArgumentError("association is unfinished in the supplied implementation"))
    p = model([s.numseg for s in props],[s.segdiam for s in props],
        [s.segenerg for s in props],[s.molmass*1000 for s in props],ka;kb=kb)
    xx = composition(q.x,nc)
    p,xx
end
function extract_species_prop(q::NamedTuple)
    props = source_props(q)
    out = [merge(s,(x=-99.0,assoflag=-99,assenerg=-99.0,assvol=-99.0)) for s in props]
    (species_prop=out,converged=true)
end
function source_state_result(t,T,P)
    (rho=t.rho_kg_m3,T=T,P=P,Z=t.Z,eta=t.eta,muskT_k=t.muskT_k,
     ln_phi_k=t.lnphi,ln_phi=t.lnphi,ares=t.Ares_J_mol,a_res=t.Ares_J_mol,
     hressRT=t.hressRT,converged=t.converged,
     message=t.message,root_count=t.root_count)
end
function pcsaft_PT(q::NamedTuple)
    p,x = source_model(q)
    T,P = positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa")
    phase = phase_name(q.phase;stable=false)
    t = state(T,P,x,p,phase)
    source_state_result(t,T,P)
end
Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)

function source_density(q; fugacity=true)
    p,x = source_model(q)
    T = positive(q.T_K,"T_K")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    r = rho/sum(x.*p.mass)
    density_domain(T,r,x,p)
    t = thermodynamics(T,r,x,p)
    P = raw_pressure(T,r,x,p).P
    ok = isfinite(P) && isfinite(t.a_reduced) && isfinite(t.Z)
    if fugacity
        phase_name(q.phase;stable=false)
        ok &= t.Z > 0 && all(isfinite,t.lnphi)
    end
    result = merge(t,(converged=ok,message=ok ? "" : "nonpositive Z or nonfinite state",
                      root_count=1,pressure_residual_Pa=0.0))
    source_state_result(result,T,P)
end
pcsaft_rhoT(q::NamedTuple) = source_density(q)
function P_pcsaft_rho(q::NamedTuple)
    r = source_density(q;fugacity=false)
    merge(r,(Psaft=r.P,))
end
function P_pcsaft_eta(q::NamedTuple)
    p,x = source_model(q)
    T = positive(q.T_K,"T_K")
    eta = positive(q.eta,"eta")
    eta < ETAMAX || throw(ArgumentError("eta exceeds closest packing"))
    rm = 6eta/(pi*moment3(T,x,p)*Navo*1e-30)
    qq = merge(q,(rho_kg_m3=rm*sum(x.*p.mass),))
    P_pcsaft_rho(qq)
end

function pcsaft_Prho(q::NamedTuple)
    p,x = source_model(q)
    P = positive(q.P_Pa,"P_Pa")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")/sum(x.*p.mass)
    phase_name(q.phase;stable=false)
    function f(T)
        e = (pi/6)*rho*Navo*1e-30*moment3(T,x,p)
        0 < e < ETAMAX || return NaN
        raw_pressure(T,rho,x,p).P-P
    end
    # The source starts at 273 K. Preserve this as the branch preference,
    # while correcting its dimensionally incorrect Newton update.
    temps = sort!(unique!(vcat(collect(exp.(range(log(0.1),log(1e6),length=220))),[273.0])))
    solutions = Float64[]
    for i in 1:length(temps)-1
        a,b = f(temps[i]),f(temps[i+1])
        isfinite(a) && abs(a) <= max(1e-6,P*1e-8) && push!(solutions,temps[i])
        if isfinite(a) && isfinite(b) && a*b < 0
            push!(solutions,bisect(f,temps[i],temps[i+1];atol=max(1e-6,P*1e-10)))
        end
    end
    if isempty(solutions)
        r = failed_state(length(x),"no temperature root in 0.1 to 1e6 K")
        return source_state_result(r,NaN,P)
    end
    T = solutions[argmin(abs.(log.(solutions ./ 273.0)))]
    t = thermodynamics(T,rho,x,p)
    ok = t.Z > 0 && abs(f(T))/P < 1e-8
    z = merge(t,(converged=ok,message=ok ? "" : "invalid inverse state",
                 root_count=length(solutions),pressure_residual_Pa=f(T)))
    source_state_result(z,T,P)
end
Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    r = pcsaft_PT(q)
    a = pcsaft_PT(merge(q,(T_K=T*(1-1e-4),)))
    b = pcsaft_PT(merge(q,(T_K=T*(1+1e-4),)))
    ok = r.converged && a.converged && b.converged
    value = ok ? -(b.rho-a.rho)/(2e-4*T*r.rho) : NaN
    (alpha_V=value,converged=ok)
end

# Pure-species heat-capacity correlation. Values and unusual signs are
# deliberately retained from active source code.
function cp0_value(name,T)
    T = positive(T,"T_K")
    name == "N2" && return 16.8
    if name == "CH4"
        return 44.0+(T-100.0)*(44.0-43.5)/(100.0-90.729)
    elseif name == "C2H6"
        return 4.60+(T-100.0)*(4.60-2.6)/(100.0-90.36)
    elseif name == "C3H8"
        return 20.542187+(T-200.0)*(20.542187+8.46700)/(200.0-89.49)
    end
    ch3 = (19.500,-0.00808,1.53e-4,-9.70e-8)
    ch2 = (-0.909,0.09500,-0.54e-4,1.19e-8)
    aromatic_negative = (-2.140,5.74e-2,-1.64e-6,-1.59e-8)
    aromatic_positive = (2.140,5.74e-2,1.64e-6,1.59e-8)
    aromatic_c = (-8.2500,1.010e-1,-1.42e-4,6.78e-8)
    acoh = (-2.810,0.11100,-1.16e-4,4.94e-8)
    cn = (36.500,7.33e-2,1.84e-4,1.03e-7)
    groups = if name == "ethylphenol"
        [(1,ch3),(1,ch2),(4,aromatic_negative),(2,aromatic_c),(1,acoh)]
    elseif name == "octane"
        [(2,ch3),(6,ch2)]
    elseif name == "C4H10"
        [(2,ch3),(2,ch2)]
    elseif name in ("benzene","C6H6")
        [(6,aromatic_positive)]
    elseif name == "CH3CN"
        [(1,ch3),(1,cn)]
    elseif name == "HCN"
        [(1,cn)]
    else
        throw(ArgumentError("no active source Cp0 correlation for $name"))
    end
    sums = [sum(n*g[j] for (n,g) in groups) for j in 1:4]
    sums[1]-37.93+(sums[2]+0.210)*T+
        (sums[3]-3.91e-4)*T^2+(sums[4]+2.06e-7)*T^3
end
function one_species(q)
    names = source_names(q)
    length(names) == 1 || throw(ArgumentError("this correlation requires one species"))
    names[1]
end
function cp0_idealgas_joback(q::NamedTuple)
    c = cp0_value(one_species(q),q.T_K)
    (Cp0_idealgas=c,converged=isfinite(c))
end
function intext_linear(q::NamedTuple)
    x,y = Float64.(q.grid_x),Float64.(q.grid_y)
    length(x) == length(y) && length(x) >= 2 ||
        throw(ArgumentError("interpolation needs equally sized vectors with at least two points"))
    all(isfinite,x) && all(isfinite,y) && all(diff(x) .> 0) ||
        throw(ArgumentError("grid must be finite and strictly increasing"))
    t = Float64(q.x0)
    isfinite(t) || throw(ArgumentError("x0 must be finite"))
    i = clamp(searchsortedlast(x,t),1,length(x)-1)
    slope = (y[i+1]-y[i])/(x[i+1]-x[i])
    (y0=y[i]+slope*(t-x[i]),dydx0=slope,d2ydx20=0.0,
     extrapolated=t < x[1] || t > x[end],converged=true)
end
function cp_solid(q::NamedTuple)
    name = one_species(q)
    path = joinpath(ROOT,"data","solid_cp",name*".csv")
    name in ("C4H10","C6H6","CH3CN","HCN") ||
        throw(ArgumentError("no source solid Cp data for $name"))
    rows = [split(s,",") for s in readlines(path)[2:end] if !isempty(strip(s))]
    t = [parse(Float64,v[1]) for v in rows]
    cp = [4.184parse(Float64,v[2]) for v in rows]
    T = positive(q.T_K,"T_K")
    t[1] <= T <= t[end] ||
        throw(ArgumentError("solid Cp temperature outside [$(t[1]),$(t[end])] K"))
    z = intext_linear((grid_x=t,grid_y=cp,x0=T))
    (Cpsolid=z.y0,converged=true)
end

function cpcv_ssound(q::NamedTuple)
    p,x = source_model(q)
    T,P = positive(q.T_K,"T_K"),positive(q.P_Pa,"P_Pa")
    z = state(T,P,x,p,phase_name(q.phase;stable=false))
    if !z.converged
        return (rho=NaN,Cp=NaN,Cv=NaN,ssound=NaN,converged=false,
                message=z.message,k_T=NaN,alpha=NaN,Cp0_idealgas=NaN)
    end
    rho = z.rho_mol_m3
    h = 1e-3
    a0 = z.Ares_J_mol
    am = R*T*(1-h)*kernel(T*(1-h),rho*Navo*1e-30,x,p).a
    ap = R*T*(1+h)*kernel(T*(1+h),rho*Navo*1e-30,x,p).a
    att = (ap-2a0+am)/(T*h)^2
    pm = raw_pressure(T,rho*(1-h),x,p).P
    pp = raw_pressure(T,rho*(1+h),x,p).P
    massrho = z.rho_kg_m3
    pr = (pp-pm)/(2h*massrho)
    kT = 1/(massrho*pr)
    pt = (raw_pressure(T*(1+h),rho,x,p).P-
          raw_pressure(T*(1-h),rho,x,p).P)/(2h*T)
    alpha = kT*pt
    names = source_names(q)
    cp0 = sum(x[i]*cp0_value(names[i],T) for i in eachindex(x))
    cv = cp0-R-T*att
    meanmass = get(q,:legacy_arithmetic_mass,false) ? sum(p.mass)/length(x) : sum(x.*p.mass)
    cp = cv+T*alpha^2/kT/massrho*meanmass
    w2 = cp/cv/kT/massrho
    ok = isfinite(cp) && isfinite(cv) && cv > 0 && cp > 0 &&
        kT > 0 && isfinite(w2) && w2 > 0
    (rho=massrho,Cp=cp,Cv=cv,ssound=ok ? sqrt(w2) : NaN,
     converged=ok,message=ok ? "" : "heat capacity or acoustic stability condition failed",
     k_T=kT,alpha=alpha,Cp0_idealgas=cp0)
end
function univ_cst(q::NamedTuple)
    (a=permutedims(A),b=permutedims(B),converged=true)
end
function resol_sys2x2(q::NamedTuple)
    a,b = Float64.(q.A),Float64.(q.B)
    size(a) == (2,2) && length(b) == 2 ||
        throw(ArgumentError("resol_sys2x2 requires a 2 by 2 matrix and length-two RHS"))
    all(isfinite,a) && all(isfinite,b) ||
        throw(ArgumentError("linear system must be finite"))
    det = a[1,1]*a[2,2]-a[2,1]*a[1,2]
    det != 0 || throw(NumericalFailure("singular 2 by 2 linear system"))
    out = [(b[1]*a[2,2]-b[2]*a[1,2])/det,
           (a[1,1]*b[2]-a[2,1]*b[1])/det]
    (X=out,converged=all(isfinite,out))
end
function binary_N2CH4_demo(q::NamedTuple)
    qq = merge((species=["N2","CH4"],x=[0.0001,0.9999],T_K=110.0),q)
    source_names(qq) == ["N2","CH4"] ||
        throw(ArgumentError("source binary demo uses species N2, CH4 in that order"))
    p,x = source_model(qq)
    r = bubble_model(qq.T_K,x,p)
    (P=r.P_Pa,y=r.y_vapor,x=x,
     rho_L=r.rho_liquid_mol_m3*sum(x.*p.mass),
     rho_V=r.converged ? r.rho_vapor_mol_m3*sum(r.y_vapor.*p.mass) : NaN,
     converged=r.converged,message=r.message)
end
function binary_curve(;T_K=110.0,N_N2=3000,x_N2_1=0.0001,x_N2_2=0.999)
    N_N2 >= 2 || throw(ArgumentError("N_N2 must be at least two"))
    0 < x_N2_1 < x_N2_2 < 1 || throw(ArgumentError("invalid source curve bounds"))
    dx = (x_N2_2-x_N2_1)/(N_N2-1)
    [binary_N2CH4_demo((T_K=T_K,x=[t,1-t])) for
        t in [x_N2_1+i*dx for i in 0:N_N2-2]]
end
function pcsaft_demo(q::NamedTuple)
    records = [
        pcsaft_PT((species=["N2","CH4"],x=[0.2,0.8],
                   T_K=90.0,P_Pa=1.5e5,phase=ph)) for ph in ("vapor","liquid")]
    (records=records,converged=all(r -> r.converged,records),
     unsupported_examples=["source ternary N2/CH4/C2H6 example: ethane and its interactions absent from the source database slice"])
end

function paper_parameters(q::NamedTuple)
    names = source_names(q)
    lines = readlines(joinpath(ROOT,"data","gross_table2.csv"))
    db = Dict{String,NamedTuple}()
    for line in lines[2:end]
        isempty(strip(line)) && continue
        v = split(line,",")
        db[String(v[1])] = (name=String(v[1]),M_g_mol=parse(Float64,v[2]),
            m=parse(Float64,v[3]),sigma_A=parse(Float64,v[4]),
            epsilon_K=parse(Float64,v[5]),Tmin_K=parse(Float64,v[6]),
            Tmax_K=parse(Float64,v[7]))
    end
    props = [haskey(db,n) ? db[n] : throw(ArgumentError("no Table 2 row for $n")) for n in names]
    (parameters=props,converged=true)
end
function alkane_parameters(q::NamedTuple)
    M = positive(q.M_g_mol,"M_g_mol")
    M >= 16.043 || throw(ArgumentError("Appendix B correlation is restricted to n-alkanes from methane upward"))
    u = (M-16.043)/M
    v = (M-2*16.043)/M
    sigma = 3.7039-0.3226*u+0.6907*u*v
    ratio = 0.06233-0.02236*u-0.01563*u*v
    eps = 150.03+80.68*u+38.96*u*v
    (m=M*ratio,sigma_A=sigma,epsilon_K=eps,m_over_M_mol_g=ratio,
     converged=true)
end

end