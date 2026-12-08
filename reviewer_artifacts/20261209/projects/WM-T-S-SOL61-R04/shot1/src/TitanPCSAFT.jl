module TitanPCSAFT

using Printf

export evaluate_state, evaluate_pressure, bubble_point
export read_database_pcsaft, extract_species_prop, pcsaft_PT, pcsaft_rhoT
export pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta, Zandmu_pcsaft_PT
export Zandmu_pcsaft_Prho, alphaV, cp_solid, cp0_idealgas_joback
export cpcv_ssound, binary_N2CH4_demo, pcsaft_demo, univ_cst
export intext_linear, resol_sys2x2, alkane_parameters, utilities

const R = 8.31446261815324
const Navo = 6.0221413e23
const angstrom_meter = 1e-10
const kB = R / Navo
const onebar_in_Pa = 1e5
const onekgm3_in_gcm3 = 1e-3
const NUMBER_PER_MOLAR = Navo * 1e-30
const ETA_MAX = pi / (3sqrt(2.0))
const DEFAULT_DATABASE = joinpath(@__DIR__, "..", "DATABASE_PCSAFT")

# Rows are i = 0:6; columns are the source indices 0:2.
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

# A small, local forward derivative type. No external differentiation library.
struct Differential <: Number
    v::Float64
    g::Vector{Float64}
end
value(a::Differential) = a.v
value(a::Real) = a
Base.:+(a::Differential, b::Differential) = Differential(a.v+b.v, a.g+b.g)
Base.:+(a::Differential, b::Real) = Differential(a.v+b, copy(a.g))
Base.:+(a::Real, b::Differential) = b+a
Base.:-(a::Differential) = Differential(-a.v, -a.g)
Base.:-(a::Differential, b::Differential) = a+(-b)
Base.:-(a::Differential, b::Real) = a+(-b)
Base.:-(a::Real, b::Differential) = a+(-b)
Base.:*(a::Differential, b::Differential) =
    Differential(a.v*b.v, a.g*b.v+b.g*a.v)
Base.:*(a::Differential, b::Real) = Differential(a.v*b, a.g*b)
Base.:*(a::Real, b::Differential) = b*a
Base.inv(a::Differential) = Differential(inv(a.v), -a.g/(a.v*a.v))
Base.:/(a::Differential, b::Differential) = a*inv(b)
Base.:/(a::Differential, b::Real) = a*inv(b)
Base.:/(a::Real, b::Differential) = a*inv(b)
function Base.:^(a::Differential, p::Integer)
    p == 0 && return Differential(1.0, zeros(length(a.g)))
    Differential(a.v^p, (p*a.v^(p-1))*a.g)
end
Base.exp(a::Differential) = Differential(exp(a.v), exp(a.v)*a.g)
Base.log(a::Differential) = Differential(log(a.v), a.g/a.v)
Base.log1p(a::Differential) = Differential(log1p(a.v), a.g/(1+a.v))
Base.sqrt(a::Differential) = Differential(sqrt(a.v), a.g/(2sqrt(a.v)))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    a::Matrix{Float64}
    b::Matrix{Float64}
end

function positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$name must be finite and positive"))
    z
end

function composition(x, n)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    length(x) == n && n > 0 || throw(ArgumentError("invalid composition dimensions"))
    z = Float64.(x)
    all(isfinite, z) && all(t -> t >= 0, z) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    s = sum(z)
    abs(s-1) <= 1e-8 || throw(ArgumentError("mole fractions must sum to one"))
    z/s
end

function make_model(m, sigma, epsilon, kij; b=nothing)
    m isa AbstractVector && sigma isa AbstractVector && epsilon isa AbstractVector ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be vectors"))
    n = length(m)
    n > 0 && length(sigma) == n && length(epsilon) == n ||
        throw(ArgumentError("parameter dimensions differ"))
    mm = [positive(v, "m") for v in m]
    ss = [positive(v, "sigma_A") for v in sigma]
    ee = [positive(v, "epsilon_K") for v in epsilon]
    kij isa AbstractMatrix && size(kij) == (n,n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk-transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i,i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij diagonal must be zero"))
    bb = b === nothing ? zeros(n,n) : Float64.(b)
    size(bb) == (n,n) && all(isfinite, bb) ||
        throw(ArgumentError("invalid interaction temperature coefficients"))
    maximum(abs.(bb-transpose(bb))) <= 1e-12 &&
        all(i -> abs(bb[i,i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("interaction temperature coefficients must be symmetric with zero diagonal"))
    Model(mm, ss, ee, kk, bb)
end

function masses_checked(mass, n)
    mass isa AbstractVector && length(mass) == n ||
        throw(ArgumentError("invalid molar-mass dimensions"))
    [positive(v, "molar_mass_g_mol") for v in mass]
end

function phase_checked(phase; stable=true)
    p = String(phase)
    p in (stable ? ("stable","liquid","vapor") : ("liquid","vapor")) ||
        throw(ArgumentError("invalid phase: $p"))
    p
end

effective_kij(M::Model, T) =
    [M.a[i,j]+1e-4*M.b[i,j]*T for i in eachindex(M.m), j in eachindex(M.m)]

function frozen_model(M::Model, T)
    Model(copy(M.m), copy(M.sigma), copy(M.epsilon),
          effective_kij(M,T), zeros(length(M.m),length(M.m)))
end

# Reduced residual Helmholtz energy and analytic compressibility.
# n is number density in molecules / angstrom^3.
# T and unrestricted x may be Differential values.
function helmholtz(T, n, x, M::Model)
    nc = length(M.m)
    d = [M.sigma[i]*(1-0.12*exp(-3*M.epsilon[i]/T)) for i in 1:nc]
    c = [sum(x[i]*M.m[i]*d[i]^j for i in 1:nc) for j in 0:3]
    eta = (pi/6)*n*c[4]
    0 < value(eta) < ETA_MAX ||
        throw(DomainError(value(eta), "packing fraction must lie between zero and closest packing"))
    u = 1-eta
    z2 = (pi/6)*n*c[3]
    mbar = c[1]

    # Algebraically identical to A.6, with density-independent moment ratios.
    # This arrangement avoids subtracting large nearly equal low-density terms.
    r12 = c[2]*c[3]/(c[1]*c[4])
    r222 = c[3]^3/(c[1]*c[4]^2)
    ahs = 3*eta*r12/u + eta*r222/u^2 + (r222-1)*log1p(-eta)
    zhs = eta/u + 3*eta*r12/u^2 + eta^2*(3-eta)*r222/u^3
    g = [1/u + (d[i]/2)*3*z2/u^2 + (d[i]/2)^2*2*z2^2/u^3 for i in 1:nc]
    rg = [eta/u^2 +
          (d[i]/2)*(3*z2/u^2+6*z2*eta/u^3) +
          (d[i]/2)^2*(4*z2^2/u^3+6*z2^2*eta/u^4) for i in 1:nc]
    ahc = mbar*ahs - sum(x[i]*(M.m[i]-1)*log(g[i]) for i in 1:nc)
    zhc = mbar*zhs - sum(x[i]*(M.m[i]-1)*rg[i]/g[i] for i in 1:nc)

    C1 = inv(1 + mbar*(8*eta-2*eta^2)/u^4 +
             (1-mbar)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/(u^2*(2-eta)^2))
    C2 = -C1^2*(mbar*(-4*eta^2+20*eta+8)/u^5 +
               (1-mbar)*(2*eta^3+12*eta^2-48*eta+40)/(u^3*(2-eta)^3))
    f1 = (mbar-1)/mbar
    f2 = (mbar-1)*(mbar-2)/mbar^2
    ai = [A[i,1]+f1*A[i,2]+f2*A[i,3] for i in 1:7]
    bi = [B[i,1]+f1*B[i,2]+f2*B[i,3] for i in 1:7]
    I1 = sum(ai[i+1]*eta^i for i in 0:6)
    I2 = sum(bi[i+1]*eta^i for i in 0:6)
    J1 = sum(ai[i+1]*(i+1)*eta^i for i in 0:6)
    J2 = sum(bi[i+1]*(i+1)*eta^i for i in 0:6)

    kij = effective_kij(M,T)
    S1 = zero(n)
    S2 = zero(n)
    for i in 1:nc, j in 1:nc
        sig = (M.sigma[i]+M.sigma[j])/2
        ep = sqrt(M.epsilon[i]*M.epsilon[j])*(1-kij[i,j])/T
        w = x[i]*x[j]*M.m[i]*M.m[j]*sig^3
        S1 = S1+w*ep
        S2 = S2+w*ep^2
    end
    adisp = -2*pi*n*I1*S1 - pi*n*mbar*C1*I2*S2
    zdisp = -2*pi*n*J1*S1 - pi*n*mbar*(C1*J2+C2*eta*I2)*S2
    (a=ahc+adisp, Z=1+zhc+zdisp, eta=eta, a_hc=ahc,
     a_disp=adisp, Z_hc=zhc, Z_disp=zdisp)
end

function pressure_at(T, rhom, x, M)
    h = helmholtz(T, rhom*NUMBER_PER_MOLAR, x, M)
    P = h.Z*R*T*rhom
    (P_Pa=P, Z=h.Z, Ares_J_mol=R*T*h.a, eta=h.eta)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K,"T_K")
    r = positive(rho_mol_m3,"rho_mol_m3")
    M = make_model(m,sigma_A,epsilon_K,kij)
    xx = composition(x,length(M.m))
    v = pressure_at(T,r,xx,M)
    ok = all(isfinite,(v.P_Pa,v.Z,v.Ares_J_mol))
    merge(v,(converged=ok,status=ok ? "ok" : "nonfinite EOS value"))
end

function state_at(T, rhom, x, M, mass)
    nc = length(x)
    nd = nc+1
    tg = zeros(nd); tg[1] = 1
    tt = Differential(T,tg)
    xd = [Differential(x[i], [j == i+1 ? 1.0 : 0.0 for j in 1:nd]) for i in 1:nc]
    h = helmholtz(tt,rhom*NUMBER_PER_MOLAR,xd,M)
    ar = h.a.v
    z = h.Z.v
    ax = h.a.g[2:end]
    mu = ar+(z-1) .+ ax .- sum(x.*ax)
    goodz = isfinite(z) && z > 0
    lnphi = goodz ? mu .- log(z) : fill(NaN,nc)
    hr = -T*h.a.g[1]+z-1
    # Public entropy convention: residual relative to ideal gas at the same T,v.
    # A.47 converts this to the same-T,P convention by adding R*log(Z).
    sr = goodz ? -ar-T*h.a.g[1] : NaN
    srpt = goodz ? sr+log(z) : NaN
    ok = goodz && all(isfinite,mu) && all(isfinite,(ar,hr,sr,srpt))
    (rho_mol_m3=rhom, rho_kg_m3=rhom*sum(x.*mass)/1000,
     Z=z, P_Pa=z*R*T*rhom, T_K=T,
     Ares_J_mol=R*T*ar, Hres_J_mol=R*T*hr, Sres_J_mol_K=R*sr,
     Sres_PT_J_mol_K=R*srpt,
     Gres_J_mol=goodz ? R*T*(ar+z-1-log(z)) : NaN,
     lnphi=lnphi, phi=exp.(lnphi), muskT_k=mu,
     eta=h.eta.v, a_reduced=ar, a_hc=h.a_hc.v, a_disp=h.a_disp.v,
     Z_hc=h.Z_hc.v, Z_disp=h.Z_disp.v,
     converged=ok, status=ok ? "ok" : "nonpositive Z or nonfinite thermodynamic value")
end

function bisect(f, lo, hi; ftol=1e-10, xtol=1e-13, maxiter=100)
    a,b = Float64(lo),Float64(hi)
    fa,fb = f(a),f(b)
    isfinite(fa) && isfinite(fb) || return nothing
    abs(fa) <= ftol && return a
    abs(fb) <= ftol && return b
    signbit(fa) != signbit(fb) || return nothing
    for it in 1:maxiter
        mid = (a+b)/2
        fm = f(mid)
        isfinite(fm) || return nothing
        if abs(fm) <= ftol || b-a <= xtol*max(abs(mid),1e-8)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a,fa = mid,fm
        else
            b,fb = mid,fm
        end
    end
    nothing
end

function eta_curve(T,x,M)
    d = M.sigma .* (1 .- 0.12 .* exp.(-3 .* M.epsilon ./ T))
    factor = 6/(pi*sum(x.*M.m.*d.^3))/NUMBER_PER_MOLAR
    f = eta -> pressure_at(T,eta*factor,x,M).P_Pa
    factor,f
end

function density_roots(T,P,x,M)
    factor, curve = eta_curve(T,x,M)
    idealeta = P/(R*T*factor)
    low = max(1e-22,min(1e-13,idealeta*1e-5))
    top = ETA_MAX*(1-1e-8)
    grid = sort(unique(vcat(
        exp.(range(log(low),log(0.02),length=90)),
        collect(range(0.02,top,length=260)))))
    vals = curve.(grid)

    # Refine stationary points detected by reversals of adjacent secants.
    # Adding these points resolves roots around most narrowly separated branches.
    deriv(e) = begin
        de = max(e*1e-5,1e-14)
        aa = max(low/2,e-de)
        bb = min(top,e+de)
        (curve(bb)-curve(aa))/(bb-aa)
    end
    extras = Float64[]
    for j in 2:length(grid)-1
        s1 = vals[j]-vals[j-1]
        s2 = vals[j+1]-vals[j]
        if isfinite(s1) && isfinite(s2) && signbit(s1) != signbit(s2)
            e = bisect(deriv,grid[j-1],grid[j+1];ftol=0.0)
            e === nothing || push!(extras,e)
        end
    end
    grid = sort(unique(vcat(grid,extras)))
    f = e -> (curve(e)-P)/P
    fv = f.(grid)
    roots = Float64[]
    for j in 1:length(grid)-1
        if !isfinite(fv[j]) || !isfinite(fv[j+1])
            continue
        end
        if abs(fv[j]) <= 1e-10 || signbit(fv[j]) != signbit(fv[j+1])
            e = bisect(f,grid[j],grid[j+1])
            if e !== nothing && deriv(e) > 0 &&
               all(r -> abs(r-e) > 1e-8*max(e,r,1e-8),roots)
                push!(roots,e)
            end
        end
    end
    sort!(roots)
    roots .* factor
end

function failed_state(T,P,nc,message)
    (rho_mol_m3=NaN,rho_kg_m3=NaN,Z=NaN,P_Pa=P,T_K=T,
     Ares_J_mol=NaN,Hres_J_mol=NaN,Sres_J_mol_K=NaN,
     Sres_PT_J_mol_K=NaN,Gres_J_mol=NaN,
     lnphi=fill(NaN,nc),phi=fill(NaN,nc),muskT_k=fill(NaN,nc),
     eta=NaN,a_reduced=NaN,a_hc=NaN,a_disp=NaN,Z_hc=NaN,Z_disp=NaN,
     converged=false,status=message)
end

function solve_state(T,P,x,M,mass,phase)
    roots = density_roots(T,P,x,M)
    isempty(roots) && return failed_state(T,P,length(x),"no mechanically stable density root found")
    if phase == "vapor"
        r = first(roots)
    elseif phase == "liquid"
        r = last(roots)
    else
        energies = [begin
            h = pressure_at(T,v,x,M)
            h.Ares_J_mol/(R*T)+h.Z-1-log(h.Z)
        end for v in roots]
        r = roots[argmin(energies)]
    end
    s = state_at(T,r,x,M,mass)
    err = abs(s.P_Pa/P-1)
    merge(s,(converged=s.converged && err <= 1e-7,
             pressure_relative_error=err, density_roots_mol_m3=roots,
             phase=phase,
             status=s.converged && err <= 1e-7 ? "ok" : "density root failed residual check"))
end

function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    T = positive(T_K,"T_K")
    P = positive(P_Pa,"P_Pa")
    M = make_model(m,sigma_A,epsilon_K,kij)
    xx = composition(x,length(M.m))
    mass = masses_checked(molar_mass_g_mol,length(xx))
    ph = phase_checked(phase)
    solve_state(T,P,xx,M,mass,ph)
end

# Pure saturation is obtained from this EOS, without a vapor-pressure correlation.
function pure_saturation(T,M,mass)
    x = [1.0]
    factor,curve = eta_curve(T,x,M)
    pscale = R*T*factor
    pressures = exp.(range(log(1e-9),log(min(1e13,max(1e4,pscale))),length=110))
    previous = nothing
    for P in pressures
        roots = density_roots(T,P,x,M)
        length(roots) >= 2 || continue
        l = state_at(T,last(roots),x,M,mass)
        v = state_at(T,first(roots),x,M,mass)
        l.converged && v.converged || continue
        delta = l.lnphi[1]-v.lnphi[1]
        if previous !== nothing && signbit(delta) != signbit(previous[2])
            f = lp -> begin
                rr = density_roots(T,exp(lp),x,M)
                length(rr) >= 2 || return NaN
                ll = state_at(T,last(rr),x,M,mass)
                vv = state_at(T,first(rr),x,M,mass)
                ll.lnphi[1]-vv.lnphi[1]
            end
            lp = bisect(f,log(previous[1]),log(P);ftol=1e-9)
            if lp !== nothing
                pp = exp(lp)
                rr = density_roots(T,pp,x,M)
                return (P_Pa=pp,rho_liquid_mol_m3=last(rr),
                        rho_vapor_mol_m3=first(rr),converged=true)
            end
        end
        previous = (P,delta)
    end
    (P_Pa=NaN,rho_liquid_mol_m3=NaN,rho_vapor_mol_m3=NaN,converged=false)
end

logistic(z) = z >= 0 ? inv(1+exp(-z)) : exp(z)/(1+exp(z))
logit(y) = log(y)-log1p(-y)

function bubble_failure(message; iterations=0, residual=Inf)
    (P_Pa=NaN,y_vapor=fill(NaN,2),rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN,converged=false,status=message,
     iterations=iterations,residual=residual)
end

function bubble_solve(T,x,M,mass; initial=nothing)
    length(x) == 2 || throw(ArgumentError("bubble point requires exactly two components"))
    if x[1] == 0 || x[2] == 0
        j = x[1] == 0 ? 2 : 1
        subM = Model([M.m[j]],[M.sigma[j]],[M.epsilon[j]],zeros(1,1),zeros(1,1))
        s = pure_saturation(T,subM,[mass[j]])
        return merge(s,(y_vapor=copy(x),status=s.converged ? "ok" : "pure saturation not found",
                        iterations=0,residual=s.converged ? 0.0 : Inf))
    end

    function residual(z)
        -20 <= z[1] <= 30 && -35 <= z[2] <= 35 || return nothing
        P = exp(z[1])
        y1 = logistic(z[2])
        y = [y1,1-y1]
        l = solve_state(T,P,x,M,mass,"liquid")
        v = solve_state(T,P,y,M,mass,"vapor")
        l.converged && v.converged || return nothing
        l.rho_mol_m3 > v.rho_mol_m3*(1+1e-5) || return nothing
        F = log.(x) .+ l.lnphi .- log.(y) .- v.lnphi
        all(isfinite,F) || return nothing
        (F=F,l=l,v=v,y=y,P=P)
    end

    seeds = Tuple{Float64,Float64}[]
    if initial !== nothing
        push!(seeds,(positive(initial[1],"initial pressure"),clamp(Float64(initial[2]),1e-12,1-1e-12)))
    end
    append!(seeds,[(100.0,0.99999),(1e4,0.99),(1e5,0.99),(1e6,0.9),
                   (1e7,0.8),(1e5,0.1),(1e6,0.1),(1e4,0.5),
                   (1e5,0.5),(1e6,0.5),(1e3,0.01),(1e7,0.01)])
    best = Inf
    totalit = 0
    for (pg,yg) in seeds
        z = [log(pg),logit(yg)]
        for it in 1:80
            totalit += 1
            s = residual(z)
            s === nothing && break
            fn = maximum(abs.(s.F))
            best = min(best,fn)
            if fn <= 1e-8
                return (P_Pa=s.P,y_vapor=s.y,
                        rho_liquid_mol_m3=s.l.rho_mol_m3,
                        rho_vapor_mol_m3=s.v.rho_mol_m3,
                        converged=true,status="ok",iterations=totalit,residual=fn)
            end
            h = 1e-4
            J = zeros(2,2)
            valid = true
            for j in 1:2
                dz = zeros(2); dz[j] = h
                sp,sm = residual(z+dz),residual(z-dz)
                if sp === nothing || sm === nothing
                    valid = false
                    break
                end
                J[:,j] = (sp.F-sm.F)/(2h)
            end
            valid || break
            det = J[1,1]*J[2,2]-J[1,2]*J[2,1]
            isfinite(det) && abs(det) > 1e-14 || break
            step = [(-s.F[1]*J[2,2]+s.F[2]*J[1,2])/det,
                    (-J[1,1]*s.F[2]+J[2,1]*s.F[1])/det]
            all(isfinite,step) || break
            step *= min(1.0,3/max(maximum(abs.(step)),3.0))
            accepted = false
            for ls in 0:15
                zz = z+step*(0.5^ls)
                ss = residual(zz)
                if ss !== nothing && maximum(abs.(ss.F)) < fn
                    z = zz
                    accepted = true
                    break
                end
            end
            accepted || break
        end
    end
    bubble_failure("no distinct liquid-vapor bubble solution found";
                   iterations=totalit,residual=best)
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = positive(T_K,"T_K")
    M = make_model(m,sigma_A,epsilon_K,kij)
    x = composition(x_liquid,length(M.m))
    mass = masses_checked(molar_mass_g_mol,length(x))
    bubble_solve(T,x,M,mass)
end

include("SourceInterfaces.jl")
include("Correlations.jl")
include("Utilities.jl")

end