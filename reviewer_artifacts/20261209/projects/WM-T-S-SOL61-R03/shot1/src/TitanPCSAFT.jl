module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point
export pcsaft_PT, pcsaft_rhoT, pcsaft_Prho, P_pcsaft_rho, P_pcsaft_eta
export Zandmu_pcsaft_PT, Zandmu_pcsaft_Prho
export read_database_pcsaft, extract_species_prop, univ_cst
export alphaV, cp_solid, cp0_idealgas_joback, cpcv_ssound
export binary_N2CH4_demo, pcsaft_demo, intext_linear, resol_sys2x2
export alkane_parameters, association_terms

const R = 8.31446261815324
const Navo = 6.0221413e23
const kB = R / Navo
const angstrom_meter = 1e-10
const onebar_in_Pa = 1e5
const ETA_MAX = pi / (3sqrt(2.0)) - 1e-8
const DATA_DIR = joinpath(@__DIR__, "..", "DATABASE_PCSAFT")

# Rows correspond to i=0:6; columns correspond to coefficient families 0:2.
const A = [
    0.9105631445 -0.3084016918 -0.0906148351
    0.6361281449 0.1860531159 0.4527842806
    2.6861347891 -2.5030047259 0.5962700728
    -26.547362491 21.419793629 -1.7241829131
    97.759208784 -65.255885330 -4.1302112531
    -159.59154087 83.318680481 13.776631870
    91.297774084 -33.746922930 -8.6728470368
]
const B = [
    0.7240946941 -0.5755498075 0.0976883116
    2.2382791861 0.6995095521 -0.2557574982
    -4.0025849485 3.8925673390 -9.1558561530
    -21.003576815 -17.215471648 20.642075974
    26.855641363 192.67226447 -38.804430052
    206.55133841 -161.82646165 93.626774077
    -355.60235612 -165.20769346 -29.666905585
]

# Small, self-contained forward differential arithmetic. No external AD package.
struct Differential
    v::Float64
    g::Vector{Float64}
end
value(x::Real) = Float64(x)
value(x::Differential) = x.v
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
Base.:/(a::Differential, b::Differential) =
    Differential(a.v/b.v, (a.g-b.g*(a.v/b.v))/b.v)
Base.:/(a::Differential, b::Real) = Differential(a.v/b, a.g/b)
Base.:/(a::Real, b::Differential) =
    Differential(a/b.v, b.g*(-a/b.v^2))
function Base.:^(a::Differential, p::Integer)
    p == 0 && return Differential(1.0, zeros(length(a.g)))
    Differential(a.v^p, a.g*(p*a.v^(p-1)))
end
Base.exp(a::Differential) = Differential(exp(a.v), a.g*exp(a.v))
Base.log(a::Differential) = Differential(log(a.v), a.g/a.v)
Base.log1p(a::Differential) = Differential(log1p(a.v), a.g/(1+a.v))

function seed(v, j, n)
    g = zeros(n)
    g[j] = 1.0
    Differential(Float64(v), g)
end

struct Model
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    kij::Matrix{Float64}
end

function positive(v, name)
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$name must be finite and positive"))
    z
end

function composition(x, n)
    length(x) == n && n > 0 || throw(ArgumentError("invalid composition dimensions"))
    z = Float64.(collect(x))
    all(t -> isfinite(t) && t >= 0, z) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    s = sum(z)
    s > 0 && abs(s-1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    z ./ s
end

function model(x, m, sigma, epsilon, mass, kij)
    n = length(m)
    all(length(v) == n for v in (sigma, epsilon, mass)) ||
        throw(ArgumentError("component parameter vectors have different lengths"))
    xx = composition(x, n)
    mm = [positive(v, "m") for v in m]
    ss = [positive(v, "sigma_A") for v in sigma]
    ee = [positive(v, "epsilon_K") for v in epsilon]
    mw = [positive(v, "molar mass") for v in mass]
    size(kij) == (n,n) || throw(ArgumentError("kij must be n by n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij contains nonfinite values"))
    maximum(abs.(kk-transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(abs(kk[i,i]) <= 1e-12 for i in 1:n) ||
        throw(ArgumentError("kij diagonal must be zero"))
    kk = (kk+transpose(kk))/2
    for i in 1:n
        kk[i,i] = 0.0
    end
    Model(xx, mm, ss, ee, mw, kk)
end

function phase_name(p; stable=true)
    s = lowercase(strip(String(p)))
    s in ("l", "liquid") && return "liquid"
    s in ("v", "vapor") && return "vapor"
    stable && s == "stable" && return s
    throw(ArgumentError("phase must be liquid, vapor$(stable ? ", or stable" : "")"))
end

function diameters(T, M)
    [M.sigma[i]*(1-0.12exp(-3M.epsilon[i]/T)) for i in eachindex(M.m)]
end

function packing_scale(T, M)
    d = diameters(T, M)
    pi/6 * sum(M.x .* M.m .* d.^3) * Navo * 1e-30
end

# n is mol/m^3. Composition derivatives hold molecular number density fixed.
function helmholtz(T, n, x, M)
    d = diameters(T, M)
    S = [sum_moment(x, M.m, d, j) for j in 0:3]
    number_density = n*Navo*1e-30
    c = pi/6*number_density
    eta = c*S[4]
    0 <= value(eta) < ETA_MAX ||
        throw(DomainError(value(eta), "packing fraction outside physical domain"))
    u = 1-eta
    mb = S[1]

    # Algebraic form of A.6 avoiding divisions by vanishing density moments.
    r = S[3]^3/(S[1]*S[4]^2)
    ahs = 3c*S[2]*S[3]/(S[1]*u) +
          c*S[3]^3/(S[1]*S[4]*u^2) + (r-1)*log1p(-eta)

    ahc = mb*ahs
    for i in eachindex(x)
        h = d[i]/2
        g = 1/u + h*3c*S[3]/u^2 + h^2*2(c*S[3])^2/u^3
        ahc = ahc-x[i]*(M.m[i]-1)*log(g)
    end

    f1 = (mb-1)/mb
    f2 = (mb-1)*(mb-2)/mb^2
    I1 = 0.0
    I2 = 0.0
    for j in 0:6
        I1 = I1+(A[j+1,1]+f1*A[j+1,2]+f2*A[j+1,3])*eta^j
        I2 = I2+(B[j+1,1]+f1*B[j+1,2]+f2*B[j+1,3])*eta^j
    end
    C1 = 1/(1 + mb*(8eta-2eta^2)/u^4 +
             (1-mb)*(20eta-27eta^2+12eta^3-2eta^4)/(u^2*(2-eta)^2))
    E1 = 0.0
    E2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sig = (M.sigma[i]+M.sigma[j])/2
        eps = sqrt(M.epsilon[i]*M.epsilon[j])*(1-M.kij[i,j])
        weight = x[i]*x[j]*M.m[i]*M.m[j]*sig^3
        E1 = E1+weight*eps/T
        E2 = E2+weight*(eps/T)^2
    end
    adisp = -2pi*number_density*I1*E1-pi*number_density*mb*C1*I2*E2
    (a=ahc+adisp, ahs=ahs, ahc=ahc, adisp=adisp, eta=eta)
end

function sum_moment(x, m, d, j)
    s = 0.0
    for i in eachindex(x)
        s = s+x[i]*m[i]*d[i]^j
    end
    s
end

function pressure_raw(T, n, M)
    z = helmholtz(T, seed(n,1,1), M.x, M)
    a = z.a
    Z = 1+n*a.g[1]
    (P=Z*R*T*n, Z=Z, a=a.v, eta=value(z.eta))
end

function properties(T, n, M; dadt_extra=0.0)
    nv = length(M.x)+2
    z = helmholtz(seed(T,2,nv), seed(n,1,nv),
                  [seed(M.x[i],i+2,nv) for i in eachindex(M.x)], M)
    a = z.a.v
    Z = 1+n*z.a.g[1]
    ax = z.a.g[3:end]
    correction = sum(M.x .* ax)
    mu = a+Z-1 .+ ax .- correction
    lnphi = Z > 0 ? mu .- log(Z) : fill(NaN,length(M.x))
    aT = z.a.g[2]+dadt_extra
    h = -T*aT+Z-1
    # Public reference entropy uses ideal gas at the same T and density.
    # A.47 relates this to the separate same-T,P residual entropy.
    s_rhoT = -T*aT-a
    s_PT = Z > 0 ? s_rhoT+log(Z) : NaN
    (rho_mol_m3=n, rho_kg_m3=n*sum(M.x .* M.mass),
     P_Pa=Z*R*T*n, Z=Z, Ares_J_mol=R*T*a,
     Hres_J_mol=R*T*h, Sres_J_mol_K=R*s_rhoT,
     Sres_rhoT_J_mol_K=R*s_rhoT, Sres_PT_J_mol_K=R*s_PT,
     lnphi=lnphi, phi=exp.(lnphi), muskT_k=mu, eta=value(z.eta),
     a_reduced=a, hressRT=h, converged=isfinite(Z) && Z > 0,
     reason=Z > 0 ? "evaluated" : "nonpositive Z; fugacity is undefined")
end

function failed(n, reason)
    (rho_mol_m3=NaN, rho_kg_m3=NaN, P_Pa=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_rhoT_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
     lnphi=fill(NaN,n), phi=fill(NaN,n), muskT_k=fill(NaN,n),
     eta=NaN, a_reduced=NaN, hressRT=NaN,
     converged=false, reason=reason)
end

function bisect(f, lo, hi; ftol=1e-10, maxiter=100)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) && flo*fhi <= 0 ||
        return (root=NaN, converged=false)
    abs(flo) <= ftol && return (root=lo, converged=true)
    abs(fhi) <= ftol && return (root=hi, converged=true)
    mid = (lo+hi)/2
    for it in 1:maxiter
        mid = (lo+hi)/2
        fm = f(mid)
        isfinite(fm) || return (root=NaN, converged=false)
        if abs(fm) <= ftol
            return (root=mid, converged=true)
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi = mid
        end
        if hi-lo <= 2e-14*max(abs(mid),1e-12)
            return (root=mid, converged=abs(fm) <= 1e-7)
        end
    end
    (root=mid, converged=abs(f(mid)) <= 1e-7)
end

function pressure_slope(T, n, M)
    h = n*1e-5
    # Root discovery samples arbitrarily close to the packing limit.
    # Use a second-order inward stencil where n+h would leave the domain.
    if (n+h)*packing_scale(T,M) >= ETA_MAX
        p0 = pressure_raw(T,n,M).P
        p1 = pressure_raw(T,n-h,M).P
        p2 = pressure_raw(T,n-2h,M).P
        return (3p0-4p1+p2)/(2h)
    end
    (pressure_raw(T,n+h,M).P-pressure_raw(T,n-h,M).P)/(2h)
end

# Find pressure roots and remove mechanically unstable roots. Extrema are
# inserted into the grid so a narrow three-root region is not simply skipped.
function density_roots(T, P, M)
    scale = packing_scale(T,M)
    grid = sort!(unique!(vcat(
        exp.(range(log(1e-15),log(0.04),length=140)),
        collect(range(0.04,ETA_MAX*(1-1e-10),length=620)))))
    f(e) = (pressure_raw(T,e/scale,M).P-P)/P
    slope(e) = pressure_slope(T,e/scale,M)
    slopes = [slope(e) for e in grid]
    extrema = Float64[]
    for i in 1:length(grid)-1
        if isfinite(slopes[i]) && isfinite(slopes[i+1]) &&
           signbit(slopes[i]) != signbit(slopes[i+1])
            lo, hi = grid[i], grid[i+1]
            sl = slopes[i]
            for it in 1:45
                md = (lo+hi)/2
                sm = slope(md)
                if signbit(sm) == signbit(sl)
                    lo, sl = md, sm
                else
                    hi = md
                end
            end
            push!(extrema,(lo+hi)/2)
        end
    end
    append!(grid,extrema)
    sort!(unique!(grid))
    egas = P/(R*T)*scale
    if 0 < egas < grid[1]
        pushfirst!(grid,max(egas*0.01,floatmin(Float64)))
    end
    vals = [f(e) for e in grid]
    roots = Float64[]
    for i in 1:length(grid)-1
        l, h = vals[i], vals[i+1]
        if isfinite(l) && isfinite(h) && l*h <= 0
            b = bisect(f,grid[i],grid[i+1])
            if b.converged
                n = b.root/scale
                if pressure_slope(T,n,M) > 0 &&
                   all(abs(log(n/r)) > 1e-7 for r in roots)
                    push!(roots,n)
                end
            end
        end
    end
    sort!(roots)
end

function select_state(T, P, M, phase)
    roots = density_roots(T,P,M)
    isempty(roots) && return failed(length(M.x),"no mechanically stable pressure root found")
    if phase == "vapor"
        n = first(roots)
    elseif phase == "liquid"
        n = last(roots)
    else
        energies = Float64[]
        for r in roots
            z = pressure_raw(T,r,M)
            push!(energies,z.a+z.Z-1-log(z.Z))
        end
        n = roots[argmin(energies)]
    end
    z = properties(T,n,M)
    if !z.converged || abs(z.P_Pa/P-1) > 1e-7
        return failed(length(M.x),"pressure root did not meet residual tolerance")
    end
    merge(z,(root_count=length(roots),phase=phase,reason="pressure root converged"))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Nonassociating PC-SAFT at fixed molar density. Negative computed pressure is
permitted as an EOS result; no fugacity is claimed for such a state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K,"T_K")
    n = positive(rho_mol_m3,"rho_mol_m3")
    M = model(x,m,sigma_A,epsilon_K,ones(length(m)),kij)
    z = pressure_raw(T,n,M)
    (P_Pa=z.P, Z=z.Z, Ares_J_mol=R*T*z.a, eta=z.eta,
     converged=all(isfinite,(z.P,z.Z,z.a)), reason="fixed-density evaluation")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density, highest-density, or lowest-Gibbs-energy mechanically
stable homogeneous root. Required Sres uses the same-T,density ideal reference;
Sres_PT_J_mol_K separately provides the same-T,P ideal reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive(T_K,"T_K")
    P = positive(P_Pa,"P_Pa")
    ph = phase_name(phase)
    M = model(x,m,sigma_A,epsilon_K,Float64.(molar_mass_g_mol)./1000,kij)
    select_state(T,P,M,ph)
end

function with_x(M,x)
    Model(Float64.(x),M.m,M.sigma,M.epsilon,M.mass,M.kij)
end

logistic(t) = t >= 0 ? 1/(1+exp(-t)) : exp(t)/(1+exp(t))
logit(t) = log(t/(1-t))

function bubble_residual(T, M, p, t)
    P = exp(p)
    y1 = logistic(t)
    if !(isfinite(P) && P > 0 && 0 < y1 < 1)
        return nothing
    end
    L = select_state(T,P,M,"liquid")
    V = select_state(T,P,with_x(M,[y1,1-y1]),"vapor")
    if !(L.converged && V.converged &&
         L.rho_mol_m3 > V.rho_mol_m3*(1+1e-5))
        return nothing
    end
    F = log.(M.x)+L.lnphi-log.([y1,1-y1])-V.lnphi
    all(isfinite,F) || return nothing
    (F=F,L=L,V=V,y=[y1,1-y1],P=P)
end

function bubble_failure(reason)
    (P_Pa=NaN,y_vapor=fill(NaN,2),rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN,converged=false,reason=reason,iterations=0)
end

function bubble_result(z,it)
    (P_Pa=z.P,y_vapor=z.y,rho_liquid_mol_m3=z.L.rho_mol_m3,
     rho_vapor_mol_m3=z.V.rho_mol_m3,converged=true,
     reason="distinct-phase pressure and fugacity residuals converged",
     iterations=it,lnphi_liquid=z.L.lnphi,lnphi_vapor=z.V.lnphi,
     fugacity_log_residual=z.F)
end

function pure_bubble(T,M)
    scale = packing_scale(T,M)
    ps = [pressure_raw(T,e/scale,M).P for e in range(1e-7,0.55,length=180)]
    pmax = maximum(ps)
    pmax > 0 || return bubble_failure("no positive pressure search interval")
    function trial(p)
        P = exp(p)
        L = select_state(T,P,M,"liquid")
        V = select_state(T,P,M,"vapor")
        if L.converged && V.converged &&
           L.rho_mol_m3 > V.rho_mol_m3*(1+1e-5)
            i = argmax(M.x)
            return (F=L.lnphi[i]-V.lnphi[i],L=L,V=V,P=P)
        end
        nothing
    end
    previous = nothing
    for lp in range(log(max(pmax*1e-14,1e-12)),log(pmax),length=110)
        z = trial(lp)
        z === nothing && continue
        if previous !== nothing && previous.z.F*z.F <= 0
            lo, hi = previous.lp, lp
            flo = previous.z.F
            for it in 1:80
                md = (lo+hi)/2
                w = trial(md)
                w === nothing && return bubble_failure("lost pure-component coexistence bracket")
                if abs(w.F) < 1e-9
                    return (P_Pa=w.P,y_vapor=copy(M.x),
                            rho_liquid_mol_m3=w.L.rho_mol_m3,
                            rho_vapor_mol_m3=w.V.rho_mol_m3,
                            converged=true,reason="pure endpoint saturation converged",
                            iterations=it)
                end
                if signbit(w.F) == signbit(flo)
                    lo, flo = md, w.F
                else
                    hi = md
                end
            end
            return bubble_failure("pure-component saturation iteration limit")
        end
        previous = (lp=lp,z=z)
    end
    bubble_failure("no distinct-phase pure-component saturation bracket")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble point. Uses fugacity equality, bounded log variables,
damped Newton iteration, and explicit rejection of identical-phase solutions.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive(T_K,"T_K")
    length(m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    M = model(x_liquid,m,sigma_A,epsilon_K,
              Float64.(molar_mass_g_mol)./1000,kij)
    minimum(M.x) == 0 && return pure_bubble(T,M)
    ystarts = unique([0.99999,0.9,0.1,M.x[1]])
    scale = packing_scale(T,M)
    pscale = R*T*0.02/scale
    pstarts = unique([100.0,1e4,1e5,1e6,pscale*0.01,pscale*0.1])
    for P0 in pstarts, y0 in ystarts
        p, t = log(P0), logit(y0)
        for it in 1:65
            z = bubble_residual(T,M,p,t)
            z === nothing && break
            normF = maximum(abs.(z.F))
            normF < 1e-8 && return bubble_result(z,it)
            h = 1e-4
            zp = bubble_residual(T,M,p+h,t)
            zm = bubble_residual(T,M,p-h,t)
            yt = bubble_residual(T,M,p,t+h)
            yb = bubble_residual(T,M,p,t-h)
            any(w -> w === nothing,(zp,zm,yt,yb)) && break
            j11 = (zp.F[1]-zm.F[1])/(2h)
            j21 = (zp.F[2]-zm.F[2])/(2h)
            j12 = (yt.F[1]-yb.F[1])/(2h)
            j22 = (yt.F[2]-yb.F[2])/(2h)
            det = j11*j22-j12*j21
            isfinite(det) && abs(det) > 1e-14 || break
            dp = (-z.F[1]*j22+j12*z.F[2])/det
            dt = (-j11*z.F[2]+z.F[1]*j21)/det
            all(isfinite,(dp,dt)) || break
            factor = min(1.0,2.0/max(abs(dp),abs(dt),1e-20))
            dp *= factor
            dt *= factor
            accepted = false
            for ls in 0:15
                step = 0.5^ls
                pn, tn = p+step*dp, t+step*dt
                abs(tn) < 32 || continue
                w = bubble_residual(T,M,pn,tn)
                if w !== nothing && maximum(abs.(w.F)) < normF
                    p, t = pn, tn
                    accepted = true
                    break
                end
            end
            accepted || break
        end
    end
    bubble_failure("no distinct-phase bubble point converged from EOS search starts")
end

function read_database_pcsaft(q::NamedTuple)
    compounds = NamedTuple[]
    interactions = NamedTuple[]
    seen = Set{String}()
    for line in eachline(joinpath(DATA_DIR,"COMPOUNDS_DATA_PC-SAFT_withASSO.data"))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        t = split(s)
        length(t) >= 8 || throw(ArgumentError("malformed compound database row"))
        name = String(t[1])
        name in seen && throw(ArgumentError("duplicate compound $name"))
        push!(seen,name)
        push!(compounds,(name=name,molmass=parse(Float64,t[2]),
             numseg=parse(Float64,t[3]),segdiam=parse(Float64,t[4]),
             segenerg=parse(Float64,t[5]),assoflag=parse(Int,t[6]),
             assenerg=parse(Float64,t[7]),assvol=parse(Float64,t[8]),
             ref=join(t[9:end]," ")))
    end
    pairs = Set{Tuple{String,String}}()
    for line in eachline(joinpath(DATA_DIR,"COMPOUNDS_DATA_PC-SAFT-PARAM_INTERAC.data"))
        s = strip(line)
        (isempty(s) || startswith(s,"#")) && continue
        t = split(s)
        length(t) >= 4 || throw(ArgumentError("malformed interaction database row"))
        n1, n2 = String(t[1]), String(t[2])
        key = n1 < n2 ? (n1,n2) : (n2,n1)
        key in pairs && throw(ArgumentError("duplicate unordered interaction pair $key"))
        push!(pairs,key)
        push!(interactions,(name1=n1,name2=n2,a=parse(Float64,t[3]),
                            b=parse(Float64,t[4]),ref=join(t[5:end]," ")))
    end
    (converged=true,compdatabase=compounds,compdatabase_interac=interactions)
end

function lookup_species(names, db)
    out = NamedTuple[]
    for name in names
        s = strip(String(name))
        idx = findfirst(c -> c.name == s,db)
        idx === nothing && throw(ArgumentError("species $s absent from supplied database"))
        push!(out,db[idx])
    end
    out
end

function source_model(q,T)
    db = read_database_pcsaft((;))
    props = lookup_species(q.species,db.compdatabase)
    names = [p.name for p in props]
    length(unique(names)) == length(names) ||
        throw(ArgumentError("duplicate species in mixture"))
    x = composition(q.x,length(props))
    kij = zeros(length(props),length(props))
    for i in eachindex(props), j in i+1:length(props)
        p = findfirst(r -> (r.name1 == names[i] && r.name2 == names[j]) ||
                          (r.name2 == names[i] && r.name1 == names[j]),
                      db.compdatabase_interac)
        p === nothing && throw(ArgumentError("missing interaction pair $(names[i])/$(names[j])"))
        r = db.compdatabase_interac[p]
        kij[i,j] = kij[j,i] = r.a+r.b*1e-4*T
    end
    any(p -> p.assoflag != 0,props) &&
        throw(ArgumentError("association is unfinished in the supplied source"))
    model(x,[p.numseg for p in props],[p.segdiam for p in props],
          [p.segenerg for p in props],[p.molmass for p in props],kij)
end

function extract_species_prop(q::NamedTuple)
    db = read_database_pcsaft((;))
    props = lookup_species(q.species,db.compdatabase)
    out = [(name=p.name,x=-99.0,molmass=p.molmass,numseg=p.numseg,
            segdiam=p.segdiam,segenerg=p.segenerg,assoflag=-99,
            assenerg=-99.0,assvol=-99.0) for p in props]
    (converged=true,species_prop=out)
end

function univ_cst(q::NamedTuple)
    (converged=true,a=permutedims(copy(A)),b=permutedims(copy(B)))
end

function native_fields(z,T)
    merge(z,(T=T,rho=z.rho_kg_m3,P=z.P_Pa,Psaft=z.P_Pa,
             ares=z.Ares_J_mol,a_res=z.Ares_J_mol,ln_phi_k=z.lnphi))
end

function correlation_temperature_derivative(q,T,n,M)
    db = read_database_pcsaft((;))
    names = strip.(String.(q.species))
    varying = any(r -> r.b != 0 && r.name1 in names && r.name2 in names,
                  db.compdatabase_interac)
    varying || return 0.0
    h = T*1e-5
    ML = source_model(q,T-h)
    MH = source_model(q,T+h)
    # Hold T and density/diameter terms fixed; differentiate only kij.
    (value(helmholtz(T,n,M.x,MH).a)-
     value(helmholtz(T,n,M.x,ML).a))/(2h)
end

function source_properties(q,T,n,M)
    extra = correlation_temperature_derivative(q,T,n,M)
    properties(T,n,M;dadt_extra=extra)
end

function pcsaft_PT(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    P = positive(q.P_Pa,"P_Pa")
    ph = phase_name(q.phase;stable=false)
    M = source_model(q,T)
    z = select_state(T,P,M,ph)
    if z.converged
        z = merge(source_properties(q,T,z.rho_mol_m3,M),
                  (phase=ph,root_count=z.root_count,reason=z.reason))
    end
    native_fields(z,T)
end

function pcsaft_rhoT(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    phase_name(q.phase;stable=false)
    M = source_model(q,T)
    n = rho/sum(M.x .* M.mass)
    native_fields(source_properties(q,T,n,M),T)
end

function P_pcsaft_rho(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    M = source_model(q,T)
    n = rho/sum(M.x .* M.mass)
    native_fields(source_properties(q,T,n,M),T)
end

function P_pcsaft_eta(q::NamedTuple)
    T = positive(q.T_K,"T_K")
    eta = positive(q.eta,"eta")
    eta < ETA_MAX || throw(ArgumentError("eta exceeds closest packing"))
    M = source_model(q,T)
    n = eta/packing_scale(T,M)
    native_fields(source_properties(q,T,n,M),T)
end

Zandmu_pcsaft_PT(q::NamedTuple) = pcsaft_PT(q)

function pcsaft_Prho(q::NamedTuple)
    P = positive(q.P_Pa,"P_Pa")
    rho = positive(q.rho_kg_m3,"rho_kg_m3")
    phase_name(q.phase;stable=false)
    function f(lp)
        T = exp(lp)
        M = source_model(q,T)
        n = rho/sum(M.x .* M.mass)
        if n*packing_scale(T,M) >= ETA_MAX
            return NaN
        end
        (pressure_raw(T,n,M).P-P)/P
    end
    grid = collect(range(log(0.01),log(1e6),length=250))
    vals = [f(t) for t in grid]
    roots = Float64[]
    for i in 1:length(grid)-1
        if isfinite(vals[i]) && isfinite(vals[i+1]) &&
           vals[i]*vals[i+1] <= 0
            b = bisect(f,grid[i],grid[i+1];ftol=1e-9)
            b.converged && push!(roots,exp(b.root))
        end
    end
    isempty(roots) && return native_fields(failed(length(q.species),
        "no temperature root in 0.01 to 1e6 K"),NaN)
    T = roots[argmin(abs.(log.(roots./273.0)))]
    z = pcsaft_rhoT(merge(q,(T_K=T,)))
    merge(z,(converged=z.converged && abs(z.P/P-1) < 1e-7,
             reason="temperature pressure root converged",
             temperature_root_count=length(roots)))
end

Zandmu_pcsaft_Prho(q::NamedTuple) = pcsaft_Prho(q)

function alphaV(q::NamedTuple)
    z = pcsaft_PT(q)
    z.converged || return (converged=false,alpha_V=NaN,reason=z.reason)
    T = positive(q.T_K,"T_K")
    h = T*1e-4
    L = pcsaft_PT(merge(q,(T_K=T-h,)))
    H = pcsaft_PT(merge(q,(T_K=T+h,)))
    ok = L.converged && H.converged
    a = ok ? -(H.rho-L.rho)/(2h*z.rho) : NaN
    (converged=ok && isfinite(a),alpha_V=a,reason=ok ? "centered density derivative" : "perturbed state failed")
end

function intext_linear(q::NamedTuple)
    x = Float64.(q.x)
    y = Float64.(q.y)
    t = Float64(q.x0)
    length(x) == length(y) && length(x) >= 2 ||
        throw(ArgumentError("interpolation requires equal vectors of length at least two"))
    all(isfinite,x) && all(isfinite,y) && isfinite(t) ||
        throw(ArgumentError("nonfinite interpolation input"))
    all(diff(x) .> 0) || throw(ArgumentError("grid must be strictly increasing"))
    i = clamp(searchsortedlast(x,t),1,length(x)-1)
    a = (y[i+1]-y[i])/(x[i+1]-x[i])
    (converged=true,y0=y[i]+a*(t-x[i]),dydx0=a,d2ydx20=0.0,
     extrapolated=t < first(x) || t > last(x))
end

function resol_sys2x2(q::NamedTuple)
    a, b = Float64.(q.A), Float64.(q.B)
    size(a) == (2,2) && length(b) == 2 ||
        throw(ArgumentError("linear system must be 2 by 2"))
    all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("nonfinite system"))
    det = a[1,1]*a[2,2]-a[2,1]*a[1,2]
    det != 0 || return (converged=false,X=fill(NaN,2),reason="singular system")
    X = [(b[1]*a[2,2]-b[2]*a[1,2])/det,
         (a[1,1]*b[2]-a[2,1]*b[1])/det]
    (converged=all(isfinite,X),X=X,reason="direct determinant solution")
end

function alkane_parameters(q::NamedTuple)
    M = positive(q.molar_mass_g_mol,"molar_mass_g_mol")
    M >= 16.043 || throw(ArgumentError("Appendix B correlation is for n-alkanes at or above methane mass"))
    f = (M-16.043)/M
    g = f*(M-2*16.043)/M
    sigma = 3.7039-0.3226*f+0.6907*g
    ratio = 0.06233-0.02236*f-0.01563*g
    epsilon = 150.03+80.68*f+38.96*g
    (converged=true,segdiam=sigma,numseg=M*ratio,segenerg=epsilon,
     m_over_M=ratio,molmass=M/1000,
     reason="Gross and Sadowski Appendix B correlation; not a database replacement")
end

function association_terms(q::NamedTuple)
    (converged=false,Zassoc=NaN,
     muskT_k_assoc=fill(NaN,length(q.species)),
     reason="supplied association_terms is unfinished and stops before producing outputs")
end

include("Caloric.jl")

function binary_N2CH4_demo(q::NamedTuple)
    species = String.(q.species)
    species == ["N2","CH4"] ||
        throw(ArgumentError("source binary demo requires species in N2, CH4 order"))
    T = positive(q.T_K,"T_K")
    M = source_model(q,T)
    z = bubble_point(T,M.x,M.m,M.sigma,M.epsilon,M.mass.*1000,M.kij)
    (converged=z.converged,P=z.P_Pa,P_bar=z.P_Pa/onebar_in_Pa,
     x=copy(M.x),y=z.y_vapor,rho_L=z.rho_liquid_mol_m3*sum(M.x .* M.mass),
     rho_V=z.rho_vapor_mol_m3*sum(z.y_vapor .* M.mass),
     reason=z.reason)
end

function binary_diagram(;T_K=110.0,N_N2=3000,x_N2_1=0.0001,x_N2_2=0.999)
    N_N2 >= 2 || throw(ArgumentError("N_N2 must be at least two"))
    grid = collect(range(x_N2_1,x_N2_2,length=N_N2))[1:end-1]
    rows = NamedTuple[]
    for x1 in grid
        z = binary_N2CH4_demo((species=["N2","CH4"],x=[x1,1-x1],T_K=T_K))
        push!(rows,merge(z,(x_N2=x1,)))
        z.converged || break
    end
    (converged=length(rows)==length(grid) && all(r.converged for r in rows),rows=rows)
end

function write_binary_diagram(result,liquid_file,vapor_file;T_K=110.0)
    open(liquid_file,"w") do io
        println(io,"# PC-SAFT-Titan migration; T = ",T_K," K")
        println(io,"# xN2(liquid) P(bar)")
        for r in result.rows
            r.converged && println(io,r.x[1]," ",r.P_bar)
        end
    end
    open(vapor_file,"w") do io
        println(io,"# PC-SAFT-Titan migration; T = ",T_K," K")
        println(io,"# yN2(vapor) P(bar)")
        for r in result.rows
            r.converged && println(io,r.y[1]," ",r.P_bar)
        end
    end
    nothing
end

function pcsaft_demo(q::NamedTuple)
    states = [pcsaft_PT((species=["N2","CH4"],x=[0.2,0.8],
                        phase=p,T_K=90.0,P_Pa=1.5e5))
              for p in ("vapor","liquid")]
    (converged=all(z.converged for z in states),states=states,
     unavailable_example="source ternary N2/CH4/C2H6 example lacks C2H6 database rows and interaction pairs in this packet")
end

end